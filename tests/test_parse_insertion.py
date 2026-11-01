"""End-to-end test of the foreign-insertion detection path in parse.py.

Instead of depending on a full UniProt/DIAMOND run, this builds a minimal,
deterministic fixture: a contig whose host-protein alignment carries a large
gap (an insertion into the contig relative to the reference), plus a second
alignment of a different-family protein covering that inserted region. parse.py
should detect the large insertion and identify it as a foreign sequence.

This is the regression guard for the core scientific behavior of the tool.
"""

import subprocess
import sys
import _synth


# DIAMOND outfmt-6 columns parse.py expects:
# qseqid sseqid pident length mismatch gapopen qstart qend sstart send
# evalue bitscore qstrand qseq_gapped sseq_gapped

# Host protein alignment: 40 matched AA columns, 40 gap columns (gap in the
# reference => insertion in the contig), then 40 matched columns.
HOST_QSEQ = 'M' * 40 + 'I' * 40 + 'M' * 40   # contig has content throughout
HOST_RSEQ = 'M' * 40 + '-' * 40 + 'M' * 40   # reference is gapped in the middle

# The inserted (foreign) protein aligns to the contig over the insertion region
# (query nt 121..240), perfectly matched.
FOREIGN_QSEQ = 'F' * 40
FOREIGN_RSEQ = 'F' * 40


def _blast_row(fields):
    return '\t'.join(str(f) for f in fields)


def _write_fixture(tmp_path):
    blast = tmp_path / 'synthetic.blast'
    rows = [
        # host: host-family protein, large gap = insertion, spans query 1..360
        _blast_row(['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80,
                    1e-50, 200.0, '+', HOST_QSEQ, HOST_RSEQ]),
        # foreign: different-family protein covering the insertion (query 121..240)
        _blast_row(['ctg1', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40,
                    1e-40, 150.0, '+', FOREIGN_QSEQ, FOREIGN_RSEQ]),
    ]
    blast.write_text('\n'.join(rows) + '\n')

    meta = tmp_path / 'metadata.tsv'
    header = ['id', 'taxonomy_id', 'organism', 'organism_classification', 'sequence_length']
    meta_rows = [
        '\t'.join(header),
        '\t'.join(['HOSTP', '100', 'Host organism',
                   _synth.ECOLI_LINEAGE, '80']),
        '\t'.join(['FOREIGNP', '200', 'Foreign organism',
                   _synth.BACILLUS_LINEAGE, '40']),
    ]
    meta.write_text('\n'.join(meta_rows) + '\n')
    return blast, meta


def test_parse_detects_foreign_insertion(tmp_path):
    blast, meta = _write_fixture(tmp_path)
    outdir = tmp_path / 'out'

    r = subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'synthetic', '--metadata_format', 'tsv'],
        capture_output=True, text=True)
    assert r.returncode == 0, f'parse failed:\nSTDOUT:\n{r.stdout}\nSTDERR:\n{r.stderr}'

    ins_file = outdir / 'synthetic.ins.tsv'
    assert ins_file.exists(), 'expected .ins.tsv output to be written'

    lines = ins_file.read_text().strip().splitlines()
    header = lines[0].split('\t')
    data_rows = [dict(zip(header, ln.split('\t'))) for ln in lines[1:]]

    assert data_rows, f'no insertion was detected; parse stdout:\n{r.stdout}'

    # the inserted protein should be the foreign one, flagged as a foreign insertion
    foreign = [row for row in data_rows if row.get('ins_name') == 'FOREIGNP']
    assert foreign, f'FOREIGNP not reported as an insertion; rows={data_rows}'
    row = foreign[0]
    assert row['foreign_insertion'] == 'True', f'insertion not flagged foreign: {row}'
    # the insertion site should be the host protein
    assert row['ins_site'] == 'HOSTP', f'unexpected insertion site: {row}'

    # Track 3 columns: a cross-family insertion has a high taxonomic distance and a
    # valid confidence score/label
    assert float(row['taxonomic_distance']) > 0.5, f'expected high tax distance: {row}'
    assert 0.0 <= float(row['confidence']) <= 1.0
    assert row['call'] in ('high', 'medium', 'low')

    # the per-contig query output reports the LCA over tied organisms. Here the host
    # and the foreign protein both hit at 100% identity, so two candidates tie and
    # the resolvable common rank is the shared ancestor (Bacteria).
    qlines = (outdir / 'synthetic.query.tsv').read_text().strip().splitlines()
    qheader = qlines[0].split('\t')
    qrow = dict(zip(qheader, qlines[1].split('\t')))
    assert 'lca' in qheader and 'num_tied_candidates' in qheader
    assert int(qrow['num_tied_candidates']) >= 2
    assert qrow['lca'] == 'Bacteria'


def _write_query_fasta(tmp_path, host_block, insertion_block, tail_block):
    """A contig whose insertion region (query 121..240) has a controllable composition."""
    contig = host_block + insertion_block + tail_block
    path = tmp_path / 'query.fasta'
    path.write_text(f'>ctg1\n{contig}\n')
    return path


def test_confidence_high_when_composition_deviates(tmp_path):
    # AT-rich host, GC-rich insertion -> strong GC/tetranucleotide deviation, which
    # combined with the cross-family taxonomy should yield a 'high' confidence call.
    blast, meta = _write_fixture(tmp_path)
    query = _write_query_fasta(tmp_path,
                               host_block='AT' * 60,         # query 1..120
                               insertion_block='GC' * 60,    # query 121..240 (the insertion)
                               # query 241..560: with the insert excised the host must
                               # hold gc_min_host_length (400 bp) for a GC comparison
                               tail_block='AT' * 160)
    outdir = tmp_path / 'out'

    r = subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'synthetic', '--metadata_format', 'tsv', '--query', str(query)],
        capture_output=True, text=True)
    assert r.returncode == 0, f'parse failed:\n{r.stderr}'

    lines = (outdir / 'synthetic.ins.tsv').read_text().strip().splitlines()
    header = lines[0].split('\t')
    row = [dict(zip(header, ln.split('\t'))) for ln in lines[1:]][0]

    # GC was extracted from the correct (non-empty) insertion window
    assert float(row['insertion_gc']) > 0.9, f'insertion GC not extracted: {row}'
    assert abs(float(row['gc_deviation'])) > 0.3, f'expected strong GC deviation: {row}'
    assert row['call'] == 'high', f'expected high-confidence call: {row}'


def test_run_summary_and_provenance(tmp_path):
    import json
    blast, meta = _write_fixture(tmp_path)
    outdir = tmp_path / 'out'
    subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'synthetic', '--metadata_format', 'tsv'],
        capture_output=True, text=True, check=True)

    # summary.txt names the foreign insertion and the dominant organism
    summary = (outdir / 'synthetic.summary.txt').read_text()
    lines = summary.splitlines()
    assert 'Foreign insertions detected: 1' in lines
    # line-scoped: the donor must appear on the ranked-insertion line under that
    # heading, not merely anywhere in the file (it is also a host-organism label
    # elsewhere in the summary)
    ranked = lines[lines.index('Foreign insertions detected: 1') + 1]
    assert ranked.lstrip().startswith('['), f'no ranked insertion line: {ranked!r}'
    assert 'FOREIGNP' in ranked and 'HOSTP' in ranked
    # 'Host organism' is this fixture's organism NAME, so it must appear under the
    # dominant-organism heading -- a whole-file substring could not tell that from
    # it appearing as a donor or in a lineage
    dom = lines.index('Dominant organism(s) (by assigned bp):')
    assert any('Host organism' in ln for ln in lines[dom + 1:dom + 5])

    # run_info.json is valid and carries provenance
    info = json.loads((outdir / 'synthetic.run_info.json').read_text())
    assert info['tool'] == 'alienist parse'
    assert info['alienist_version']
    assert info['parameters']['metadata_format'] == 'tsv'
    assert info['counts']['large_insertions_identified'] == 1


def test_parse_threads_path_matches(tmp_path):
    # exercise the fork-based multiprocessing path (--threads 2) and confirm the
    # foreign insertion is still detected (parity with the sequential path)
    blast, meta = _write_fixture(tmp_path)
    outdir = tmp_path / 'out'
    r = subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'synthetic', '--metadata_format', 'tsv', '--threads', '2'],
        capture_output=True, text=True)
    assert r.returncode == 0, f'parse --threads 2 failed:\n{r.stderr}'
    lines = (outdir / 'synthetic.ins.tsv').read_text().strip().splitlines()
    header = lines[0].split('\t')
    rows = [dict(zip(header, ln.split('\t'))) for ln in lines[1:]]
    assert any(row['ins_name'] == 'FOREIGNP' and row['foreign_insertion'] == 'True' for row in rows)


def _write_host_only_fixture(tmp_path):
    """A contig with a host gene carrying a large gap, but no protein hit covering
    the inserted region -> an *unidentified* large insertion (lands in .calls.tsv)."""
    blast = tmp_path / 'hostonly.blast'
    blast.write_text(_blast_row(
        ['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80,
         1e-50, 200.0, '+', HOST_QSEQ, HOST_RSEQ]) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text(
        _synth.META_HEADER + '\n'
        'HOSTP\t100\tHost organism\tBacteria;Proteobacteria;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia\t80\n')
    return blast, meta


def test_calls_tsv_reports_unidentified_insertion(tmp_path):
    blast, meta = _write_host_only_fixture(tmp_path)
    outdir = tmp_path / 'out'
    subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'synthetic', '--metadata_format', 'tsv'],
        capture_output=True, text=True, check=True)

    lines = (outdir / 'synthetic.calls.tsv').read_text().strip().splitlines()
    header = lines[0].split('\t')
    assert header == ['contig', 'type', 'coord_system', 'start', 'end', 'length', 'within_protein']
    rows = [dict(zip(header, ln.split('\t'))) for ln in lines[1:]]
    ins_large = [r for r in rows if r['type'] == 'INS_large']
    assert ins_large, f'expected an unidentified large insertion in .calls.tsv; rows={rows}'
    r = ins_large[0]
    assert r['coord_system'] == 'query'
    assert r['within_protein'] == 'HOSTP'
    assert int(r['length']) >= 100


def _write_donor_selection_fixture(tmp_path):
    """An insertion with two candidate donors:
      - DECOYP: spans the insertion, ordered first (lower qstart), but only a couple of
        bases match inside the insertion window (low within-window identity);
      - DONORP: the true donor, starts *inside* the insertion and matches it ~fully.
    This catches two bugs: (1) the candidate filter used the reference-side point and
    excluded a donor starting inside the insertion; (2) the best-candidate comparison
    mixed a fraction with a percentage, so the first candidate always won."""
    rows = [
        # host with a large gap -> insertion at query 121..240
        _blast_row(['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80,
                    1e-50, 200.0, '+', HOST_QSEQ, HOST_RSEQ]),
        # decoy: spans the insertion (qstart 100 < 121), only 2 AA match in the window
        _blast_row(['ctg1', 'DECOYP', 30.0, 67, 65, 0, 100, 300, 1, 67,
                    1e-10, 80.0, '+', 'A' * 67, 'C' * 7 + 'AA' + 'C' * 58]),
        # true donor: starts inside the insertion (qstart 124 > 121), matches fully
        _blast_row(['ctg1', 'DONORP', 100.0, 39, 0, 0, 124, 240, 1, 39,
                    1e-30, 140.0, '+', 'F' * 39, 'F' * 39]),
    ]
    blast = tmp_path / 'donor.blast'
    blast.write_text('\n'.join(rows) + '\n')

    fra = _synth.FRANCISELLA_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    eco = _synth.ECOLI_LINEAGE
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t665\tFrancisella tularensis subsp. novicida\t{fra}\t80',
        f'DECOYP\t1428\tBacillus thuringiensis\t{bac}\t67',
        f'DONORP\t562\tEscherichia coli K12\t{eco}\t39',
    ]) + '\n')
    return blast, meta


def test_insertion_donor_is_highest_identity(tmp_path):
    # the real donor (high within-window identity), not the spanning decoy, must be chosen
    blast, meta = _write_donor_selection_fixture(tmp_path)
    outdir = tmp_path / 'out'
    subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'donor', '--metadata_format', 'tsv'],
        capture_output=True, text=True, check=True)

    lines = (outdir / 'donor.ins.tsv').read_text().strip().splitlines()
    header = lines[0].split('\t')
    rows = [dict(zip(header, ln.split('\t'))) for ln in lines[1:]]
    assert rows, 'no insertion identified'
    row = rows[0]
    assert row['ins_name'] == 'DONORP', f'wrong donor selected: {row["ins_name"]}'
    assert row['ins_organism'].startswith('Escherichia')
    assert float(row['identity_global']) > 50  # the true donor, not the ~5% decoy


def _write_conflict_fixture(tmp_path):
    """A chimeric contig: Francisella host genes in one region, a recombined Bacillus
    block in a disjoint region. parse should assign two winner families to the same
    contig -> an organism conflict (the large-recombination case, e.g. Cry-in-Francisella)."""
    M = 'M' * 100  # clean, gapless alignment (no insertions; we only want a family conflict)
    rows = [
        # Francisella host genes, contig region 1..600
        _blast_row(['ctg_chimera', 'SECA_FRATN', 99.0, 100, 0, 0, 1, 300, 1, 100, 1e-50, 200.0, '+', M, M]),
        _blast_row(['ctg_chimera', 'DNAA_FRATN', 99.0, 100, 0, 0, 301, 600, 1, 100, 1e-50, 200.0, '+', M, M]),
        # Bacillus recombined block, disjoint region 700..1300
        _blast_row(['ctg_chimera', 'CRYA_BACTU', 97.0, 100, 0, 0, 700, 1000, 1, 100, 1e-45, 190.0, '+', M, M]),
        _blast_row(['ctg_chimera', 'CRYB_BACTU', 97.0, 100, 0, 0, 1001, 1300, 1, 100, 1e-45, 190.0, '+', M, M]),
    ]
    blast = tmp_path / 'conflict.blast'
    blast.write_text('\n'.join(rows) + '\n')

    fra = _synth.FRANCISELLA_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'SECA_FRATN\t665\tFrancisella tularensis subsp. novicida\t{fra}\t100',
        f'DNAA_FRATN\t665\tFrancisella tularensis subsp. novicida\t{fra}\t100',
        f'CRYA_BACTU\t1428\tBacillus thuringiensis\t{bac}\t100',
        f'CRYB_BACTU\t1428\tBacillus thuringiensis\t{bac}\t100',
    ]) + '\n')
    return blast, meta


def test_organism_conflict_is_reported(tmp_path):
    import json
    blast, meta = _write_conflict_fixture(tmp_path)
    outdir = tmp_path / 'out'
    subprocess.run(
        [sys.executable, '-m', 'alienist.parse',
         '-i', str(blast), '-s', str(meta), '-o', str(outdir),
         '-b', 'chimera', '--metadata_format', 'tsv'],
        capture_output=True, text=True, check=True)

    # the contig with two families is written to .query_conflicts.tsv
    lines = (outdir / 'chimera.query_conflicts.tsv').read_text().strip().splitlines()
    assert len(lines) > 1, 'expected a conflict row'
    conflict_row = next(ln for ln in lines[1:] if ln.startswith('ctg_chimera'))
    assert 'Francisellaceae' in conflict_row and 'Bacillaceae' in conflict_row

    # the count is reflected in the summary and provenance
    info = json.loads((outdir / 'chimera.run_info.json').read_text())
    assert info['counts']['conflict_contigs'] >= 1
    assert 'Organism conflicts:      1' in (outdir / 'chimera.summary.txt').read_text()


def test_host_gc_excludes_the_insert(tmp_path):
    """A4 in parse: host_gc is the contig without the insert, so the deviation is
    measured against the host, not against host-plus-insert."""
    from alienist import global_functions as gf
    from Bio import SeqIO
    FRA = _synth.Organism('Francisella tularensis', 263,
                          ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Thiotrichales',
                           'Francisellaceae', 'Francisella'])
    ECO = _synth.Organism('Escherichia coli', 562,
                          ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Enterobacterales',
                           'Enterobacteriaceae', 'Escherichia'])
    case = _synth.InsertionCase()
    case.add_insertion('ctg', 'HOST_FRA', FRA, 'DONOR_ECO', ECO, host_gc=0.30, ins_gc=0.70)
    out = case.run(str(tmp_path))
    row = out.insertion('DONOR_ECO')
    assert row is not None
    contig = str(next(SeqIO.parse(str(tmp_path / 'genome.fasta'), 'fasta')).seq)
    start, end = (int(x) for x in row['ins_loci_coordinates'].split('-'))
    expected = gf.gc_content(contig[:start - 1] + contig[end:])
    assert float(row['host_gc']) == expected
    assert float(row['host_gc']) < gf.gc_content(contig)


def test_no_gc_deviation_against_a_host_of_only_short_flanks(tmp_path):
    """Audit 2026-11-01 L5: with the insert excised, a short contig leaves only
    the flanks as "host"; 80 bp of host read |GC deviation| >= 0.10 on 7.8% of
    native inserts. Below gc_min_host_length the GC signal is left out."""
    blast, meta = _write_fixture(tmp_path)
    query = _write_query_fasta(tmp_path, host_block='AT' * 60, insertion_block='GC' * 60,
                               tail_block='AT' * 60)        # 240 bp of host < 400
    outdir = tmp_path / 'out'
    r = subprocess.run([sys.executable, '-m', 'alienist.parse', '-i', str(blast), '-s', str(meta),
                        '-o', str(outdir), '-b', 's', '--metadata_format', 'tsv', '--query', str(query)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    lines = (outdir / 's.ins.tsv').read_text().strip().splitlines()
    row = dict(zip(lines[0].split('\t'), lines[1].split('\t')))
    assert row['gc_deviation'] == '' and row['insertion_gc'] == ''
