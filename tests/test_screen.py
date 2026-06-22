"""End-to-end tests for the two-pass `screen` orchestrator using a real (tiny)
DIAMOND database.

These are gated on `diamond` being available on PATH (skipped otherwise, e.g.
in environments without the external binary). They build a small protein DB and
a synthetic contig containing a host gene interrupted by a foreign gene, then
assert that `propol screen` produces the correct final foreign-insertion call.

The headline case uses a divergent insertion that the fast pass misses but the
sensitive second pass recovers -- validating the tiered design and the
coordinate-remap/merge path.
"""

import os
import sys
import shutil
import subprocess

import pytest

pytestmark = pytest.mark.skipif(shutil.which('diamond') is None,
                                reason='diamond binary not available on PATH')

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_AA = 'ACDEFGHIKLMNPQRSTVWY'
_CODON = {'A': 'GCT', 'R': 'CGT', 'N': 'AAT', 'D': 'GAT', 'C': 'TGT', 'Q': 'CAA',
          'E': 'GAA', 'G': 'GGT', 'H': 'CAT', 'I': 'ATT', 'L': 'CTT', 'K': 'AAA',
          'M': 'ATG', 'F': 'TTT', 'P': 'CCT', 'S': 'TCT', 'T': 'ACT', 'W': 'TGG',
          'Y': 'TAT', 'V': 'GTT'}


def _back_translate(protein):
    return ''.join(_CODON[a] for a in protein)


def _make_protein(seed, n):
    """Deterministic pseudo-random protein of length n+1 (starts with M)."""
    x = seed
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) & 0x7fffffff
        out.append(_AA[x % 20])
    return 'M' + ''.join(out)


def _mutate(protein, rate_pct, seed):
    """Mutate ~rate_pct of residues (keeping the leading M) to diverge a sequence."""
    x = seed
    out = list(protein)
    for i in range(1, len(out)):
        x = (1103515245 * x + 12345) & 0x7fffffff
        if (x % 100) < rate_pct:
            x = (1103515245 * x + 12345) & 0x7fffffff
            out[i] = _AA[x % 20]
    return ''.join(out)


def _build_db_and_meta(work):
    """Build the DIAMOND DB and TSV metadata for HOSTP + FOREIGNP. Returns paths."""
    host = _make_protein(42, 219)
    foreign = _make_protein(99999, 99)

    db_faa = os.path.join(work, 'db.faa')
    with open(db_faa, 'w') as f:
        f.write(f'>HOSTP\n{host}\n>FOREIGNP\n{foreign}\n')

    db = os.path.join(work, 'db.dmnd')
    subprocess.run(['diamond', 'makedb', '--in', db_faa, '--db', db],
                   check=True, capture_output=True)

    meta = os.path.join(work, 'meta.tsv')
    rows = [
        'id\ttaxonomy_id\torganism\torganism_classification\tsequence_length',
        f'HOSTP\t100\tHost organism\tBacteria;Proteobacteria;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia\t{len(host)}',
        f'FOREIGNP\t200\tForeign organism\tBacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus\t{len(foreign)}',
    ]
    with open(meta, 'w') as f:
        f.write('\n'.join(rows) + '\n')
    return host, foreign, db, meta


def _contig_with_insertion(work, host, insert_protein):
    """Host gene split in half by the inserted gene, written as a nucleotide contig."""
    contig = _back_translate(host[:110]) + _back_translate(insert_protein) + _back_translate(host[110:])
    path = os.path.join(work, 'contig.fasta')
    with open(path, 'w') as f:
        f.write(f'>ctg1\n{contig}\n')
    return path


def _build_host_only_db(work, host):
    """A reduced 'fast' database containing only the host protein."""
    faa = os.path.join(work, 'hostonly.faa')
    with open(faa, 'w') as f:
        f.write(f'>HOSTP\n{host}\n')
    db = os.path.join(work, 'hostonly.dmnd')
    subprocess.run(['diamond', 'makedb', '--in', faa, '--db', db],
                   check=True, capture_output=True)
    return db


def _run_screen(query, db, meta, outdir, extra=None):
    cmd = [sys.executable, '-m', 'propol.screen',
           '-q', query, '-d', db, '-s', meta, '-o', outdir, '-b', 'syn',
           '--metadata_format', 'tsv',
           # tiny DBs crash DIAMOND's '--fast' mode; 'default' is the fast pass here
           '--fast_sensitivity', 'default',
           '--sensitive_sensitivity', 'very-sensitive']
    if extra:
        cmd += extra
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)


def _read_ins(outdir):
    path = os.path.join(outdir, 'syn.ins.tsv')
    lines = open(path).read().strip().splitlines()
    header = lines[0].split('\t')
    return [dict(zip(header, ln.split('\t'))) for ln in lines[1:]]


def test_screen_detects_identical_insertion(tmp_path):
    work = str(tmp_path)
    host, foreign, db, meta = _build_db_and_meta(work)
    contig = _contig_with_insertion(work, host, foreign)   # identical to DB protein
    outdir = os.path.join(work, 'out')

    r = _run_screen(contig, db, meta, outdir)
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'

    rows = _read_ins(outdir)
    foreign_rows = [x for x in rows if x['ins_name'] == 'FOREIGNP']
    assert foreign_rows, f'foreign insertion not detected; rows={rows}'
    assert foreign_rows[0]['foreign_insertion'] == 'True'
    assert foreign_rows[0]['ins_site'] == 'HOSTP'


def test_screen_recovers_divergent_insertion_via_second_pass(tmp_path):
    work = str(tmp_path)
    host, foreign, db, meta = _build_db_and_meta(work)
    # ~54% identity: the fast pass misses this, the sensitive second pass recovers it
    divergent = _mutate(foreign, 45, 7)
    contig = _contig_with_insertion(work, host, divergent)
    outdir = os.path.join(work, 'out')

    r = _run_screen(contig, db, meta, outdir, extra=['--keep_intermediate'])
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'

    # the fast pass must have flagged an unidentified-insertion region (the ROI)
    regions_file = os.path.join(outdir, 'syn_screen_work', 'pass1_parse', 'p1.ins_regions.tsv')
    region_lines = open(regions_file).read().strip().splitlines()
    assert len(region_lines) > 1, 'expected the fast pass to emit an insertion region'

    # the sensitive second pass must have run and produced hits
    pass2 = os.path.join(outdir, 'syn_screen_work', 'pass2.blast')
    assert os.path.exists(pass2) and os.path.getsize(pass2) > 0, 'sensitive pass produced no hits'

    # and the merged final result must identify the foreign insertion
    rows = _read_ins(outdir)
    foreign_rows = [x for x in rows if x['ins_name'] == 'FOREIGNP']
    assert foreign_rows, f'divergent foreign insertion not recovered; rows={rows}'
    assert foreign_rows[0]['foreign_insertion'] == 'True'
    assert foreign_rows[0]['ins_site'] == 'HOSTP'


def test_screen_fast_database_is_used_for_first_pass(tmp_path):
    # The fast pass uses a reduced database (host only, no foreign protein), so it
    # cannot identify the insertion -> a region is emitted; the sensitive pass uses
    # the full database and recovers the foreign protein. This proves the reduced
    # fast database is genuinely used for the first pass.
    work = str(tmp_path)
    host, foreign, full_db, meta = _build_db_and_meta(work)
    fast_db = _build_host_only_db(work, host)
    contig = _contig_with_insertion(work, host, foreign)   # identical foreign in the contig
    outdir = os.path.join(work, 'out')

    r = _run_screen(contig, full_db, meta, outdir,
                    extra=['--fast_database', fast_db, '--keep_intermediate'])
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'

    # the host-only fast pass must leave the insertion unidentified -> a region
    regions_file = os.path.join(outdir, 'syn_screen_work', 'pass1_parse', 'p1.ins_regions.tsv')
    region_lines = open(regions_file).read().strip().splitlines()
    assert len(region_lines) > 1, 'expected the host-only fast pass to emit an insertion region'

    # the sensitive pass against the full database recovers the foreign protein
    rows = _read_ins(outdir)
    foreign_rows = [x for x in rows if x['ins_name'] == 'FOREIGNP']
    assert foreign_rows, f'foreign insertion not recovered with reduced fast db; rows={rows}'
    assert foreign_rows[0]['foreign_insertion'] == 'True'
