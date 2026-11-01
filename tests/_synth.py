"""Shared synthetic-sequence builder for Alienist tests.

Deterministic (LCG-seeded, no `random`) helpers to construct tiny genomes,
protein databases, metadata, and ground truth for spike-in test cases. Used by
the spike-in scenario suite (test_spikein.py) and by the older diamond-gated
tests (test_screen/test_pipeline/test_cluster), which import the primitives from
here instead of keeping local copies.
"""

import os
import sys
import json
import csv
import shutil
import subprocess

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_AA = 'ACDEFGHIKLMNPQRSTVWY'

# Synonymous codon table. The FIRST codon of each amino acid is the historical
# default (matches the single-codon table the older tests used), so the default
# back-translation is unchanged. The full lists let us bias GC content while
# preserving the protein exactly (synonymous substitutions).
_CODONS = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],
    'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
    'N': ['AAT', 'AAC'],
    'D': ['GAT', 'GAC'],
    'C': ['TGT', 'TGC'],
    'Q': ['CAA', 'CAG'],
    'E': ['GAA', 'GAG'],
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],
    'H': ['CAT', 'CAC'],
    'I': ['ATT', 'ATC', 'ATA'],
    'L': ['CTT', 'CTC', 'CTA', 'CTG', 'TTA', 'TTG'],
    'K': ['AAA', 'AAG'],
    'M': ['ATG'],
    'F': ['TTT', 'TTC'],
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],
    'W': ['TGG'],
    'Y': ['TAT', 'TAC'],
    'V': ['GTT', 'GTC', 'GTA', 'GTG'],
}
# default single codon per AA (back-compat with the old tests)
_CODON = {aa: codons[0] for aa, codons in _CODONS.items()}

_COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def _gc(seq):
    seq = seq.upper()
    return (seq.count('G') + seq.count('C')) / len(seq) if seq else 0.0


# ---- protein / dna primitives ---------------------------------------------

def make_protein(seed, n):
    """Deterministic pseudo-random protein of length n+1 (always starts with M)."""
    x = seed
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) & 0x7fffffff
        out.append(_AA[x % 20])
    return 'M' + ''.join(out)


def mutate(protein, rate_pct, seed):
    """Diverge a protein by ~rate_pct of residues (keeping the leading M)."""
    x = seed
    out = list(protein)
    for i in range(1, len(out)):
        x = (1103515245 * x + 12345) & 0x7fffffff
        if (x % 100) < rate_pct:
            x = (1103515245 * x + 12345) & 0x7fffffff
            out[i] = _AA[x % 20]
    return ''.join(out)


def back_translate(protein, target_gc=None):
    """Back-translate a protein to DNA. With target_gc set, pick the synonymous
    codon closest to that GC fraction for each residue (protein preserved exactly),
    biasing the encoded region's GC content. Default (None) uses the first codon."""
    if target_gc is None:
        return ''.join(_CODON[a] for a in protein)
    out = []
    for a in protein:
        codons = _CODONS[a]
        best = min(codons, key=lambda c: abs(_gc(c) - target_gc))
        out.append(best)
    return ''.join(out)


def random_dna(seed, n, gc=0.5):
    """Deterministic non-coding nucleotide filler of length n at ~target GC.

    The base within the GC/AT pair is chosen from a high bit of the LCG state.
    The low bit of a power-of-two-modulus LCG alternates with period two, and
    with two LCG steps per base it was constant, so every sequence this
    produced contained only two letters (A/G or C/T, by seed parity): a
    purine-only "random" filler with no tetranucleotide structure to speak of.
    """
    x = seed
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) & 0x7fffffff
        is_gc = (x % 1000) < int(gc * 1000)
        x = (1103515245 * x + 12345) & 0x7fffffff
        pick = (x >> 16) & 1
        if is_gc:
            out.append('G' if pick else 'C')
        else:
            out.append('A' if pick else 'T')
    return ''.join(out)


def revcomp(dna):
    return dna.translate(_COMP)[::-1]


# ---- organism / spike-in case builder -------------------------------------

class Organism:
    def __init__(self, name, taxid, lineage):
        self.name = name
        self.taxid = taxid
        self.lineage = list(lineage)   # root -> leaf; family=lineage[-2], genus=lineage[-1]

    @property
    def family(self):
        return self.lineage[-2] if len(self.lineage) >= 2 else self.lineage[-1]


class SpikeCase:
    """Collects proteins (for the DB + metadata) and contigs (the genome), plus a
    machine-readable ground-truth dict, and runs the Alienist pipeline on them."""

    def __init__(self):
        self._proteins = {}        # id -> (seq, Organism)
        self._contigs = []         # (name, dna)
        self.truth = {'foreign': [], 'non_foreign_identified': [],
                      'organisms': [], 'conflicts': [], 'expect_no_foreign': False}

    # registration ---------------------------------------------------------
    def add_protein(self, pid, seq, organism):
        self._proteins[pid] = (seq, organism)
        return pid

    def add_contig(self, name, dna):
        self._contigs.append((name, dna))
        return name

    # emission -------------------------------------------------------------
    def emit(self, d):
        os.makedirs(d, exist_ok=True)
        genome = os.path.join(d, 'genome.fasta')
        faa = os.path.join(d, 'proteins.faa')
        meta = os.path.join(d, 'metadata.tsv')
        truth = os.path.join(d, 'truth.json')

        with open(genome, 'w') as f:
            for name, dna in self._contigs:
                f.write(f'>{name}\n{dna}\n')
        with open(faa, 'w') as f:
            for pid, (seq, _org) in self._proteins.items():
                f.write(f'>{pid}\n{seq}\n')
        with open(meta, 'w') as f:
            f.write('\t'.join(['id', 'taxonomy_id', 'organism',
                               'organism_classification', 'sequence_length']) + '\n')
            for pid, (seq, org) in self._proteins.items():
                f.write('\t'.join([pid, str(org.taxid), org.name,
                                   ';'.join(org.lineage), str(len(seq))]) + '\n')
        with open(truth, 'w') as f:
            json.dump(self.truth, f, indent=2)
        return {'dir': d, 'genome': genome, 'faa': faa, 'meta': meta, 'truth': truth}

    # run ------------------------------------------------------------------
    def run(self, d, basename='case', sensitivity='more-sensitive'):
        paths = self.emit(d)
        db = os.path.join(d, 'db.dmnd')
        subprocess.run(['diamond', 'makedb', '--in', paths['faa'], '--db', db],
                       check=True, capture_output=True)
        aln = os.path.join(d, 'aln.blast')
        # DIAMOND's default is every core; under host load that has stalled in its
        # thread join (see the pytest timeout note in pyproject.toml), and two
        # threads are ample for these tiny inputs
        r = subprocess.run([sys.executable, '-m', 'alienist.align',
                            '-q', paths['genome'], '-d', db, '-o', aln,
                            '--sensitivity', sensitivity, '--threads', '2'],
                           cwd=REPO_ROOT, capture_output=True, text=True)
        assert r.returncode == 0, f'align failed:\n{r.stderr}'
        out = os.path.join(d, 'out')
        r = subprocess.run([sys.executable, '-m', 'alienist.parse',
                            '-i', aln, '-s', paths['meta'], '-o', out,
                            '-b', basename, '--metadata_format', 'tsv',
                            '--query', paths['genome']],
                           cwd=REPO_ROOT, capture_output=True, text=True)
        assert r.returncode == 0, f'parse failed:\n{r.stderr}'
        return ParsedOutputs(out, basename)


class ParsedOutputs:
    """Reads the parse output files for tolerant assertions."""

    def __init__(self, outdir, basename):
        self.dir = outdir
        self.base = basename
        self.ins = _read_tsv(os.path.join(outdir, basename + '.ins.tsv'))
        self.query = _read_tsv(os.path.join(outdir, basename + '.query.tsv'))
        self.conflicts = _read_tsv(os.path.join(outdir, basename + '.query_conflicts.tsv'))
        self.calls = _read_tsv(os.path.join(outdir, basename + '.calls.tsv'))
        self.composition = _read_tsv(os.path.join(outdir, basename + '.composition.tsv'))
        self.foreign_regions = _read_tsv(os.path.join(outdir, basename + '.foreign_regions.tsv'))
        sp = os.path.join(outdir, basename + '.summary.txt')
        self.summary = open(sp).read() if os.path.exists(sp) else ''

    # convenience views ----------------------------------------------------
    def foreign(self):
        return [r for r in self.ins if r.get('foreign_insertion') == 'True']

    def insertion(self, ins_name):
        for r in self.ins:
            if r.get('ins_name') == ins_name:
                return r
        return None

    def organisms(self):
        return {r.get('name') for r in self.query}


# ---- shared metadata fixtures ---------------------------------------------
#
# These three lineages and the TSV metadata header were hand-written at ~20 sites
# across seven test modules. Duplicated fixture text drifts: a rank inserted in
# one copy and not the others makes two tests disagree about what "same family"
# means, silently and without either failing. Defining them once means a change
# is a change everywhere.

#: header line of the `--metadata_format tsv` metadata file `parse` reads
META_HEADER = 'id\ttaxonomy_id\torganism\torganism_classification\tsequence_length'

#: semicolon-separated lineages, in the shape the TSV loader expects
ECOLI_LINEAGE = ('Bacteria;Proteobacteria;Gammaproteobacteria;'
                 'Enterobacterales;Enterobacteriaceae;Escherichia')
BACILLUS_LINEAGE = 'Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus'
FRANCISELLA_LINEAGE = ('Bacteria;Proteobacteria;Gammaproteobacteria;'
                       'Thiotrichales;Francisellaceae;Francisella')


def meta_row(entry, taxid, organism, lineage, length):
    """One row of the TSV metadata file."""
    return '\t'.join([entry, str(taxid), organism, lineage, str(length)])


def write_metadata(path, rows):
    """Write a TSV metadata file with the standard header. Returns `path`."""
    with open(path, 'w') as f:
        f.write('\n'.join([META_HEADER] + list(rows)) + '\n')
    return path


def read_tsv(path):
    """Rows of a TSV output as dicts. Missing file -> no rows.

    Public so tests can assert on a NAMED COLUMN rather than searching the whole
    file for a substring: `'DONORP' in open(f).read()` also passes when the donor
    lands in the target column, or in a lineage, which is the opposite finding.
    """
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


#: kept for the in-module callers below
_read_tsv = read_tsv


def diamond_available():
    return shutil.which('diamond') is not None


# ---- deterministic hand-built insertion cases (parse-only, no DIAMOND) ------
#
# DIAMOND's identity through a synthetic insertion gap is sequence-dependent and
# often dips below the organism-assignment threshold, making real-diamond
# insertion tests flaky. Instead we hand-build the gapped DIAMOND alignment (the
# host protein with a reference gap = the insert, plus the donor hit) so detection
# is deterministic. A query FASTA with controllable GC drives gc_deviation.

def blast_row(fields):
    return '\t'.join(str(f) for f in fields)


class InsertionCase:
    """A parse-only insertion scenario. Each insertion is a host alignment with a
    40-codon reference gap; the inserted region spans query [q0+120, q0+239]. The
    query FASTA sets that region to `ins_gc` and the rest to `host_gc`."""

    HOST_QSEQ = 'M' * 40 + 'I' * 40 + 'M' * 40
    HOST_RSEQ = 'M' * 40 + '-' * 40 + 'M' * 40

    def __init__(self):
        self._rows = []                 # diamond tabular rows
        self._proteins = {}             # id -> (seqlen, Organism)
        self._regions = {}              # contig -> list of (start, end, gc) for FASTA
        self._contig_gc = {}            # contig -> background gc
        self._tsds = {}                 # contig -> list of (start, end, repeat) to plant
        self.truth = {'foreign': [], 'non_foreign': []}
        # protein id -> (family, genus) to write as the rank-resolved columns
        # uniref_metadata adds ('' = unresolved at that rank); when empty the
        # metadata has no such columns, like UniProt-derived metadata
        self.rank_labels = {}

    def add_host_contig(self, contig, host_id, host_org, q0=1, host_gc=0.40):
        """A contig cleanly assigned to one organism (no insertion, no conflict).
        Used to build a whole foreign contig: give it a different family than the
        genome's dominant one."""
        qseq = 'M' * 120
        self._rows.append(blast_row([contig, host_id, 99.0, 120, 0, 0, q0, q0 + 359,
                                     1, 120, 1e-50, 200.0, '+', qseq, qseq]))
        self._proteins[host_id] = (120, host_org)
        self._regions.setdefault(contig, []).append((q0, q0 + 359, host_gc))
        self._contig_gc[contig] = host_gc

    def add_insertion(self, contig, host_id, host_org, donor_id, donor_org,
                      q0=1, host_gc=0.40, ins_gc=0.40, strand='+', expect_foreign=True,
                      upstream_query_gaps=0, plant_tsd=None, donor_codons=(0, 40),
                      identified=True):
        """One host gene interrupted by a 120 nt inserted element.

        upstream_query_gaps=N inserts N query-gap columns (reference residues
        the query lacks) upstream of the insertion in the host HSP; the MSA
        column frame then drifts 3*N nt from the true content coordinates,
        while the element still occupies query [q0+120, q0+239]. plant_tsd
        writes that exact repeat immediately 5' and 3' of the element in the
        generated FASTA (a target-site duplication at the element boundaries).
        donor_codons=(first, n) aligns the donor protein to only n codons of
        the element starting at codon `first` (a partial-donor HSP whose span
        differs from the element's)."""
        ins_a, ins_b = q0 + 120, q0 + 239          # inserted region (query coords)
        n_gaps = upstream_query_gaps
        if n_gaps:
            host_qseq = 'M' * 40 + '-' * n_gaps + 'I' * 40 + 'M' * 40
            host_rseq = 'M' * (40 + n_gaps) + '-' * 40 + 'M' * 40
            host_rlen = 80 + n_gaps
        else:
            host_qseq, host_rseq, host_rlen = self.HOST_QSEQ, self.HOST_RSEQ, 80
        # host: gapped alignment spanning q0..q0+359
        self._rows.append(blast_row([contig, host_id, 99.0, 120, 0, 1, q0, q0 + 359,
                                     1, host_rlen, 1e-50, 200.0, '+', host_qseq, host_rseq]))
        # donor: matches (part of) the inserted region with high within-window
        # identity. identified=False omits it, leaving the insertion unidentified
        # (the .ins_regions.tsv ROI path used by screen's sensitive pass).
        if identified:
            first_codon, n_codons = donor_codons
            dqs = ins_a + first_codon * 3
            dqe = dqs + n_codons * 3 - 1
            if strand == '+':
                qs, qe = dqs, dqe
            else:
                qs, qe = dqe, dqs                  # DIAMOND reports qstart>qend on minus strand
            self._rows.append(blast_row([contig, donor_id, 100.0, n_codons, 0, 0, qs, qe,
                                         1, n_codons, 1e-40, 150.0, strand,
                                         'F' * n_codons, 'F' * n_codons]))
            self._proteins[donor_id] = (40, donor_org)
        self._proteins[host_id] = (host_rlen, host_org)
        self._regions.setdefault(contig, []).append((ins_a, ins_b, ins_gc))
        self._contig_gc[contig] = host_gc
        if plant_tsd:
            self._tsds.setdefault(contig, []).append((ins_a, ins_b, plant_tsd))
        (self.truth['foreign'] if expect_foreign else self.truth['non_foreign']).append(
            {'contig': contig, 'donor': donor_id, 'site': host_id})

    def run(self, d, basename='ins', extra_args=None):
        os.makedirs(d, exist_ok=True)
        blast = os.path.join(d, 'aln.blast')
        with open(blast, 'w') as f:
            f.write('\n'.join(self._rows) + '\n')
        meta = os.path.join(d, 'metadata.tsv')
        with open(meta, 'w') as f:
            cols = ['id', 'taxonomy_id', 'organism', 'organism_classification', 'sequence_length']
            if self.rank_labels:
                cols += ['family', 'genus']
            f.write('\t'.join(cols) + '\n')
            for pid, (seqlen, org) in self._proteins.items():
                fields = [pid, str(org.taxid), org.name, ';'.join(org.lineage), str(seqlen)]
                if self.rank_labels:
                    fields += list(self.rank_labels.get(pid, ('', '')))
                f.write('\t'.join(fields) + '\n')
        # query FASTA: background host_gc with the inserted regions set to ins_gc
        genome = os.path.join(d, 'genome.fasta')
        with open(genome, 'w') as f:
            for contig, regions in self._regions.items():
                length = max(e for _s, e, _g in regions) + 300
                seq = list(random_dna(4242, length, gc=self._contig_gc[contig]))
                for i, (s, e, gc) in enumerate(regions):
                    block = random_dna(900 + i, e - s + 1, gc=gc)
                    seq[s - 1:e] = list(block)
                # plant target-site duplications immediately flanking their element
                for s, e, repeat in self._tsds.get(contig, []):
                    k = len(repeat)
                    seq[s - 1 - k:s - 1] = list(repeat)
                    seq[e:e + k] = list(repeat)
                f.write(f'>{contig}\n{"".join(seq)}\n')
        out = os.path.join(d, 'out')
        cmd = [sys.executable, '-m', 'alienist.parse', '-i', blast, '-s', meta,
               '-o', out, '-b', basename, '--metadata_format', 'tsv', '--query', genome]
        if extra_args:
            cmd += list(extra_args)
        r = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
        assert r.returncode == 0, f'parse failed:\n{r.stderr}'
        return ParsedOutputs(out, basename)


def write_taxdump(d, nodes):
    """Write a minimal NCBI taxdump (nodes.dmp + names.dmp) into directory d.

    `nodes` is an iterable of (taxid, parent_taxid, rank, scientific_name).
    Returns d (the taxdump directory path)."""
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'nodes.dmp'), 'w') as fo:
        for taxid, parent, rank, _name in nodes:
            fo.write(f'{taxid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n')
    with open(os.path.join(d, 'names.dmp'), 'w') as fo:
        for taxid, _parent, _rank, name in nodes:
            fo.write(f'{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n')
    return d
