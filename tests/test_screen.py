"""End-to-end tests for the two-pass `screen` orchestrator using a real (tiny)
DIAMOND database.

These are gated on `diamond` being available on PATH (skipped otherwise, e.g.
in environments without the external binary). They build a small protein DB and
a synthetic contig containing a host gene interrupted by a foreign gene, then
assert that `alienist screen` produces the correct final foreign-insertion call.

The headline case uses a divergent insertion that the fast pass misses but the
sensitive second pass recovers -- validating the tiered design and the
coordinate-remap/merge path.
"""

import os
import sys
import shutil
import subprocess

import pytest

pytestmark = [pytest.mark.diamond, pytest.mark.skipif(shutil.which('diamond') is None,
                                reason='diamond binary not available on PATH')]

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

import _synth
from _synth import make_protein as _make_protein, back_translate as _back_translate, mutate as _mutate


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
        _synth.META_HEADER,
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
    cmd = [sys.executable, '-m', 'alienist.screen',
           '-q', query, '-d', db, '-s', meta, '-o', outdir, '-b', 'syn',
           '--metadata_format', 'tsv',
           # tiny DBs crash DIAMOND's '--fast' mode; 'default' is the fast pass here
           '--fast_sensitivity', 'default',
           '--sensitive_sensitivity', 'very-sensitive',
           # DIAMOND defaults to every core and has stalled under host load
           '-t', '2']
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


def test_screen_passes_taxdump_through_for_rank_aware_calls(tmp_path):
    # rank-aware graded foreign calls were previously unreachable via screen:
    # --taxdump was silently dropped
    from _synth import write_taxdump
    work = str(tmp_path)
    host, foreign, db, meta = _build_db_and_meta(work)
    contig = _contig_with_insertion(work, host, foreign)
    taxdump = write_taxdump(os.path.join(work, 'taxdump'), [
        (1, 1, 'no rank', 'root'),
        (2, 1, 'phylum', 'Proteobacteria'),
        (3, 1, 'phylum', 'Firmicutes'),
        (100, 2, 'species', 'Host organism'),
        (200, 3, 'species', 'Foreign organism'),
    ])
    outdir = os.path.join(work, 'out')
    r = _run_screen(contig, db, meta, outdir, extra=['--taxdump', taxdump])
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'
    rows = _read_ins(outdir)
    foreign_rows = [x for x in rows if x['ins_name'] == 'FOREIGNP']
    assert foreign_rows
    # divergence_rank populated proves --taxdump reached the final parse
    assert foreign_rows[0]['divergence_rank'] not in ('', None)
    assert foreign_rows[0]['foreign_call'] == 'foreign'


def test_screen_with_a_differently_named_fast_database_and_fast_metadata(tmp_path):
    """Audit 2026-11-01 H4: the documented `--fast_database uniref90.dmnd` next to
    UniProt metadata could not work. The fast database names proteins
    `UniRef90_*`; one metadata file served both passes, so the fast-pass parse
    found none of its subjects (exit 1), or with UniRef metadata the final parse
    dropped every sensitive-pass donor. --fast_metadata parses the fast pass with
    the fast database's own metadata and gives the final parse both files."""
    work = str(tmp_path)
    host, foreign, full_db, meta = _build_db_and_meta(work)
    # a UniRef-style fast database: the host protein under a cluster ID
    fast_faa = os.path.join(work, 'u90.faa')
    with open(fast_faa, 'w') as f:
        f.write(f'>UniRef90_HOSTP\n{host}\n')
    fast_db = os.path.join(work, 'u90.dmnd')
    subprocess.run(['diamond', 'makedb', '--in', fast_faa, '--db', fast_db],
                   check=True, capture_output=True)
    fast_meta = os.path.join(work, 'u90.tsv')
    with open(fast_meta, 'w') as f:
        f.write(_synth.META_HEADER + '\n')
        f.write(f'UniRef90_HOSTP\t100\tHost organism\tBacteria;Proteobacteria;Gammaproteobacteria;'
                f'Enterobacterales;Enterobacteriaceae;Escherichia\t{len(host)}\n')
    contig = _contig_with_insertion(work, host, foreign)

    # without --fast_metadata the fast-pass parse cannot name its subjects
    r = _run_screen(contig, full_db, meta, os.path.join(work, 'without'),
                    extra=['--fast_database', fast_db])
    assert r.returncode != 0
    assert '--fast_metadata' in r.stdout + r.stderr

    outdir = os.path.join(work, 'with')
    r = _run_screen(contig, full_db, meta, outdir,
                    extra=['--fast_database', fast_db, '--fast_metadata', fast_meta])
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'
    rows = _read_ins(outdir)
    donor = [x for x in rows if x['ins_name'] == 'FOREIGNP']
    assert donor and donor[0]['foreign_insertion'] == 'True', rows
    # the host was assigned from the fast pass's UniRef rows
    import csv
    query = list(csv.DictReader(open(os.path.join(outdir, 'syn.query.tsv')), delimiter='\t'))
    assert any(q['family'] == 'Enterobacteriaceae' for q in query), query


# ---- a reduced fast database names a cluster representative ----------------------

def _build_rep_db_and_meta(work, host, foreign):
    """A reduced fast database in which the insert's closest protein (FOREIGNP) is
    replaced by a divergent cluster representative (REPP, about 60% identical), and
    metadata naming every protein in either database."""
    rep = _mutate(foreign, 40, 11)
    faa = os.path.join(work, 'rep.faa')
    with open(faa, 'w') as f:
        f.write(f'>HOSTP\n{host}\n>REPP\n{rep}\n')
    db = os.path.join(work, 'rep.dmnd')
    subprocess.run(['diamond', 'makedb', '--in', faa, '--db', db], check=True, capture_output=True)
    meta = os.path.join(work, 'meta.tsv')
    with open(meta, 'a') as f:
        f.write(f'REPP\t300\tRepresentative organism\tBacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Geobacillus\t{len(rep)}\n')
    return db


def test_screen_realigns_an_insert_named_after_a_cluster_representative(tmp_path):
    work = str(tmp_path)
    host, foreign, full_db, meta = _build_db_and_meta(work)
    fast_db = _build_rep_db_and_meta(work, host, foreign)
    contig = _contig_with_insertion(work, host, foreign)
    outdir = os.path.join(work, 'out')

    r = _run_screen(contig, full_db, meta, outdir,
                    extra=['--fast_database', fast_db, '--keep_intermediate',
                           '--min_donor_identity', '50'])
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'

    # the premise: the fast pass named the representative, so it emitted no unidentified region
    work_dir = os.path.join(outdir, 'syn_screen_work')
    p1 = open(os.path.join(work_dir, 'pass1_parse', 'p1.ins.tsv')).read()
    assert 'REPP' in p1, f'expected the fast pass to identify the representative:\n{p1}'
    assert len(open(os.path.join(work_dir, 'pass1_parse', 'p1.ins_regions.tsv')).read().strip().splitlines()) == 1

    # the sensitive pass ran on the insert, and the closest protein is now the donor
    assert os.path.getsize(os.path.join(work_dir, 'pass2.blast')) > 0
    names = [x['ins_name'] for x in _read_ins(outdir)]
    assert 'FOREIGNP' in names and 'REPP' not in names, names


def _args(fast, full='full.dmnd'):
    import argparse
    return argparse.Namespace(fast_database=fast, database=full)


def _write_p1(tmp_path, regions='', ins='', hits=()):
    from alienist import screen
    d = tmp_path / 'p1'
    d.mkdir()
    (d / 'p1.ins_regions.tsv').write_text('contig\tstart\tend\n' + regions)
    (d / 'p1.ins.tsv').write_text('ins_name\tins_site\tins_loci_name\tins_loci_coordinates\n' + ins)
    blast = tmp_path / 'pass1.blast'
    blast.write_text(''.join(_blast_row(*h) for h in hits))
    return screen, str(d), str(blast)


def _blast_row(contig, qstart, qend):
    return '\t'.join([contig, 'sp|X|P', '90', '100', '1', '0', str(qstart), str(qend)] + ['1'] * 7) + '\n'


def test_second_pass_regions_adds_identified_inserts_only_with_a_reduced_database(tmp_path):
    screen, d, blast = _write_p1(tmp_path, regions='c1\t10\t20\n', ins='A\tH\tc2\t100-200\n')
    assert screen.second_pass_regions(_args('rep.dmnd'), d, blast) == [('c1', 10, 20), ('c2', 100, 200)]
    assert screen.second_pass_regions(_args(None), d, blast) == [('c1', 10, 20)]
    assert screen.second_pass_regions(_args('full.dmnd'), d, blast) == [('c1', 10, 20)]


def test_second_pass_regions_does_not_repeat_a_span(tmp_path):
    # two database entries for the host protein report one insert twice
    screen, d, blast = _write_p1(tmp_path, regions='c1\t10\t20\n',
                                 ins='A\tH1\tc2\t100-200\nA\tH2\tc2\t100-200\nB\tH\tc1\t10-20\n')
    assert screen.second_pass_regions(_args('rep.dmnd'), d, blast) == [('c1', 10, 20), ('c2', 100, 200)]


def test_second_pass_regions_includes_the_host_gene_around_the_insert(tmp_path):
    # the host HSP spans the insert (qend < qstart on the minus strand), a hit inside
    # the insert and one on another contig do not widen it
    screen, d, blast = _write_p1(tmp_path, ins='A\tH\tc1\t16131-17261\n',
                                 hits=[('c1', 18476, 14631), ('c1', 16132, 17259), ('c2', 1, 99999)])
    assert screen.second_pass_regions(_args('rep.dmnd'), d, blast) == [('c1', 16131, 17261), ('c1', 14631, 18476)]


def test_widen_merges_spans_that_share_a_host_gene(tmp_path):
    from alienist import screen
    blast = tmp_path / 'p.blast'
    blast.write_text(_blast_row('c1', 100, 900) + _blast_row('c1', 5000, 5100))
    got = screen.widen_to_containing_hits([('c1', 200, 300), ('c1', 500, 600), ('c1', 2000, 2100)], str(blast))
    assert got == [('c1', 100, 900), ('c1', 2000, 2100)]


def test_identified_insert_regions_skips_unreadable_rows(tmp_path):
    from alienist import screen
    p = tmp_path / 'x.ins.tsv'
    p.write_text('ins_loci_name\tins_loci_coordinates\nc1\tnot-a-span\nc2\t5\nc3\t7-9\n')
    assert screen.identified_insert_regions(str(p)) == [('c3', 7, 9)]
    assert screen.identified_insert_regions(str(tmp_path / 'absent.tsv')) == []
