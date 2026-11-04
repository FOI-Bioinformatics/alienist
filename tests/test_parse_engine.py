"""In-process unit tests for the parse engine.

Tier-2 made alienist.parse importable with a main(argv) entry point, so the core
engine can now be exercised WITHOUT shelling out. These tests call parse.main()
directly (giving real line coverage of the engine) and unit-test get_winner's
organism-selection logic against hand-built module state.

No DIAMOND, no network; fully deterministic.
"""

import pytest
import alienist.parse as parse
from alienist import global_functions as gf
import _synth


# DIAMOND outfmt-6 columns parse.py expects:
# qseqid sseqid pident length mismatch gapopen qstart qend sstart send
# evalue bitscore qstrand qseq_gapped sseq_gapped
HOST_QSEQ = 'M' * 40 + 'I' * 40 + 'M' * 40
HOST_RSEQ = 'M' * 40 + '-' * 40 + 'M' * 40
ECO = _synth.ECOLI_LINEAGE
BAC = _synth.BACILLUS_LINEAGE


def _row(fields):
    return '\t'.join(str(f) for f in fields)


def _write_fixture(tmp_path):
    """A host gene with a 40-codon gap (insertion) and a different-family donor
    covering the inserted region -> a detectable foreign insertion."""
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join([
        _row(['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', HOST_QSEQ, HOST_RSEQ]),
        _row(['ctg1', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40]),
    ]) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t100\tHost organism\t{ECO}\t80',
        f'FOREIGNP\t200\tForeign organism\t{BAC}\t40',
    ]) + '\n')
    return str(blast), str(meta)


def _read_tsv(path):
    return gf.read_tsv(str(path))


# ---- main(argv) in-process -------------------------------------------------

def test_main_returns_zero_and_detects_foreign_insertion(tmp_path):
    blast, meta = _write_fixture(tmp_path)
    out = tmp_path / 'out'
    rc = parse.main(['-i', blast, '-s', meta, '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 0
    ins = _read_tsv(out / 'x.ins.tsv')
    foreign = [r for r in ins if r['ins_name'] == 'FOREIGNP']
    assert foreign, f'foreign insertion not detected: {ins}'
    assert foreign[0]['foreign_insertion'] == 'True'
    assert foreign[0]['ins_site'] == 'HOSTP'


def test_main_reports_lca_and_assignment_confidence(tmp_path):
    blast, meta = _write_fixture(tmp_path)
    out = tmp_path / 'out'
    assert parse.main(['-i', blast, '-s', meta, '-o', str(out), '-b', 'x',
                       '--metadata_format', 'tsv']) == 0
    q = _read_tsv(out / 'x.query.tsv')
    assert q, 'expected query rows'
    # the reference-bias columns are emitted and the tied host/foreign share Bacteria
    assert {'lca', 'num_tied_candidates', 'resolved_rank', 'assignment_confidence'} <= set(q[0])
    assert any(r['lca'] == 'Bacteria' and int(r['num_tied_candidates']) >= 2 for r in q)


def test_main_returns_one_on_missing_input(tmp_path):
    rc = parse.main(['-i', str(tmp_path / 'nope.blast'), '-s', str(tmp_path / 'nope.tsv'),
                     '-o', str(tmp_path / 'out')])
    assert rc == 1


def test_main_returns_one_on_bad_metadata_columns(tmp_path):
    blast, _ = _write_fixture(tmp_path)
    bad = tmp_path / 'bad.tsv'
    bad.write_text('id\torganism\n' 'HOSTP\tHost\n')   # missing required columns
    rc = parse.main(['-i', blast, '-s', str(bad), '-o', str(tmp_path / 'out'),
                     '-b', 'x', '--metadata_format', 'tsv'])
    assert rc == 1


def test_main_is_repeatable_in_process(tmp_path):
    # module-global engine state must be reset per call (Tier-2 guarantee)
    blast, meta = _write_fixture(tmp_path)
    for i in range(2):
        out = tmp_path / f'out{i}'
        assert parse.main(['-i', blast, '-s', meta, '-o', str(out), '-b', 'x',
                           '--metadata_format', 'tsv']) == 0
        ins = _read_tsv(out / 'x.ins.tsv')
        assert any(r['ins_name'] == 'FOREIGNP' for r in ins)


# ---- get_winner unit test (hand-built module state) ------------------------

def _entry(idx, taxid, qstart, qend, ident):
    return {'idx': idx, 'taxid': taxid, 'qname': 'ctg', 'qcoords': [qstart, qend],
            'rname': f'r{idx}', 'ident_protein': ident}


def _ctx(entries, numbp=None, lineages=None, identity_key='ident_protein'):
    """A ParseContext for the assignment functions.

    These used to be five monkeypatch.setattr calls per test against parse's
    module globals, with raising=False -- so renaming a global would silently
    create a new attribute and the tests would keep passing against stale
    defaults. Passing a real context makes the dependency explicit and a rename
    a hard failure.
    """
    return parse.ParseContext(
        hits=entries,
        identity_key=identity_key,
        expected_ident=90,
        min_donor_ident=90,
        lca_margin=2.0,
        taxids_sID_entry=lineages or {
            1: {'organism_classification': ['Bacteria', 'Proteobacteria', 'Escherichia']},
            2: {'organism_classification': ['Bacteria', 'Firmicutes', 'Bacillus']},
        },
        taxids_numBP_tot=numbp or {1: 200, 2: 100},
        taxid2organism={1: 'Escherichia coli', 2: 'Bacillus subtilis'},
    )


def test_get_winner_selects_organism_with_more_proteins():
    # taxid 1 has two non-overlapping high-identity hits, taxid 2 has one.
    # get_winner sorts by (#proteins, mean identity, total mapped bp), so taxid 1 wins.
    entries = {
        'd0': _entry('d0', 1, 1, 100, 95.0),
        'd1': _entry('d1', 1, 200, 300, 95.0),
        'd2': _entry('d2', 2, 400, 500, 95.0),
    }
    ctx = _ctx(entries, numbp={1: 200, 2: 100})

    result = parse.get_winner(ctx, set(entries), expected_ident=90)
    assert result and result['winner'] == 1
    assert result['diamond_idxs'] == {'d0', 'd1'}


def test_get_winner_excludes_previous_winner():
    # taxid 1 (two hits) and taxid 2 (one hit) at disjoint ranges on one contig.
    # A first pass wins taxid 1; re-running with taxid 1 excluded (the iterative
    # assignment mechanism) must surface taxid 2 from the remaining ranges.
    entries = {
        'd0': _entry('d0', 1, 1, 100, 95.0),
        'd1': _entry('d1', 1, 200, 300, 95.0),
        'd2': _entry('d2', 2, 400, 500, 95.0),
    }
    ctx = _ctx(entries, numbp={1: 200, 2: 100})

    first = parse.get_winner(ctx, set(entries), expected_ident=90)
    assert first['winner'] == 1
    second = parse.get_winner(ctx, set(entries), expected_ident=90,
                              exclude_ranges_with_taxids={1})
    assert second and second['winner'] == 2
    assert second['diamond_idxs'] == {'d2'}


def test_get_winner_returns_false_when_all_below_threshold():
    entries = {'d0': _entry('d0', 1, 1, 100, 50.0)}   # below expected_ident
    ctx = _ctx(entries, numbp={1: 100})
    assert parse.get_winner(ctx, set(entries), expected_ident=90) is False


# ---- guarded DIAMOND parsing (malformed input) -----------------------------

def test_split_diamond_line_accepts_15_columns():
    row = _row(['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80,
                1e-50, 200.0, '+', 'MMMM', 'MMMM'])
    fields = parse.split_diamond_line(row, line_number=1)
    assert len(fields) == parse.DIAMOND_NUM_COLUMNS
    assert fields[1] == 'HOSTP'


def test_split_diamond_line_rejects_default_outfmt6():
    # a default `--outfmt 6` line has 12 columns (no strand/qseq/sseq)
    row = _row(['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0])
    with pytest.raises(parse.DiamondFormatError) as exc:
        parse.split_diamond_line(row, line_number=7)
    msg = str(exc.value)
    assert 'expected 15' in msg and 'got 12' in msg and 'line 7' in msg


def test_main_reports_clean_error_on_malformed_alignment(tmp_path):
    blast = tmp_path / 'aln.blast'
    # 12-column default outfmt-6 (missing qstrand/qseq_gapped/sseq_gapped)
    blast.write_text('ctg1\tHOSTP\t70.0\t120\t0\t1\t1\t360\t1\t80\t1e-50\t200.0\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text(_synth.META_HEADER + '\n'
                    f'HOSTP\t100\tHost\t{ECO}\t80\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 1


# ---- provenance manifest (run_info.json) -----------------------------------

def test_run_info_records_provenance(tmp_path):
    import json
    blast, meta = _write_fixture(tmp_path)
    out = tmp_path / 'out'
    rc = parse.main(['-i', blast, '-s', meta, '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 0
    ri = json.loads((out / 'x.run_info.json').read_text())
    # input checksum present and stable
    assert ri['input_alignment']['sha256'] and len(ri['input_alignment']['sha256']) == 64
    assert ri['metadata_database']['sha256']
    # environment + timestamp + execution mode
    assert ri['timestamp_utc'].endswith('Z')
    assert set(ri['environment']) >= {'python', 'platform', 'git_commit'}
    assert ri['execution_mode'] in ('sequential',) or ri['execution_mode'].startswith('fork')
    # the effective scoring parameters that decided every call
    assert 'region_high' in ri['stat_params'] and 'composition_fdr' in ri['stat_params']
    assert ri['parameters']['min_donor_identity'] is not None


def test_run_info_input_checksum_is_deterministic(tmp_path):
    import json
    blast, meta = _write_fixture(tmp_path)
    hashes = []
    for i in range(2):
        out = tmp_path / f'out{i}'
        parse.main(['-i', blast, '-s', meta, '-o', str(out), '-b', 'x',
                    '--metadata_format', 'tsv'])
        hashes.append(json.loads((out / 'x.run_info.json').read_text())['input_alignment']['sha256'])
    assert hashes[0] == hashes[1]


# ---- assigned base pairs are a union, not a per-segment sum -----------------
#
# No test asserted an assigned-bp value before, which is why an over-count that
# could exceed the contig length shipped. These pin the arithmetic end to end.

def test_assigned_bp_never_exceeds_contig_length(tmp_path):
    import os
    from _synth import InsertionCase, Organism
    eco = Organism('Escherichia coli', 100,
                   ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                    'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])
    bac = Organism('Bacillus subtilis', 200,
                   ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales',
                    'Bacillaceae', 'Bacillus'])
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', eco, 'DONORP', bac)
    out = case.run(str(tmp_path))

    contig_len = None
    for line in open(os.path.join(out.dir, '..', 'genome.fasta')):
        if not line.startswith('>'):
            contig_len = len(line.strip())
            break
    assert contig_len

    for row in out.query:
        numbp_uniq = int(row['numBP_uniq'])
        assert 0 < numbp_uniq <= contig_len, (
            f"numBP_uniq {numbp_uniq} exceeds the contig length {contig_len}")


def test_summary_total_matches_the_sum_of_query_rows(tmp_path):
    from _synth import InsertionCase, Organism
    eco = Organism('Escherichia coli', 100,
                   ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                    'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])
    bac = Organism('Bacillus subtilis', 200,
                   ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales',
                    'Bacillaceae', 'Bacillus'])
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', eco, 'DONORP', bac)
    out = case.run(str(tmp_path))
    expected = sum(int(r['numBP_uniq']) for r in out.query)
    line = [ln for ln in out.summary.splitlines() if 'Total assigned bp' in ln]
    assert line, 'summary must report a total assigned bp'
    assert int(line[0].split()[-1]) == expected


def test_hit_exactly_at_expected_ident_is_assigned():
    # the boundary is inclusive (>=). A silent revert to > would drop every hit
    # sitting exactly on the threshold, which is the common case when a caller
    # sets --expected_ident to a round number.
    entries = {
        'd0': _entry('d0', 1, 1, 100, 90.0),      # exactly at the threshold
        'd1': _entry('d1', 1, 200, 300, 90.0),
    }
    ctx = _ctx(entries, numbp={1: 600})
    winner = parse.get_winner(ctx, set(entries), expected_ident=90)
    assert winner is not False, 'a hit exactly at --expected_ident must be assigned'
    assert winner['winner'] == 1


# ---- build_indices (pure, extracted from main) -----------------------------
#
# These lookups were built inline in main(), so exercising them meant running a
# whole parse. As a pure function they can be checked directly.

def _hit(idx, ctg, taxid, organism, sID, qstart, qend, numbp):
    return {'idx': idx, 'qname': ctg, 'taxid': taxid, 'organism': organism,
            'sID': sID, 'qcoords': [qstart, qend], 'numBP_aligned_noGaps': numbp}


def _meta(lineage, seqlen=100):
    return {'organism_classification': lineage, 'sequence_length': seqlen}


def test_build_indices_groups_by_contig_and_taxid():
    hits = {
        'd0': _hit('d0', 'ctg1', 1, 'E. coli', 'P1', 100, 200, 100),
        'd1': _hit('d1', 'ctg1', 1, 'E. coli', 'P1', 300, 400, 100),
        'd2': _hit('d2', 'ctg2', 2, 'B. subtilis', 'P2', 50, 150, 80),
    }
    meta = {'P1': _meta(['Bacteria', 'Proteobacteria', 'Escherichia']),
            'P2': _meta(['Bacteria', 'Firmicutes', 'Bacillus'])}
    idx = parse.build_indices(hits, meta)

    assert idx.ctg_diamond_idxs['ctg1'] == {'d0', 'd1'}
    assert idx.ctg_diamond_idxs['ctg2'] == {'d2'}
    assert idx.taxid2organism == {1: 'E. coli', 2: 'B. subtilis'}
    assert idx.taxids_numBP_tot == {1: 200, 2: 80}


def test_build_indices_coordinate_index_is_sorted_for_bisect():
    hits = {
        'd0': _hit('d0', 'ctg1', 1, 'E', 'P1', 900, 1000, 50),
        'd1': _hit('d1', 'ctg1', 1, 'E', 'P1', 100, 200, 50),
        'd2': _hit('d2', 'ctg1', 1, 'E', 'P1', 500, 600, 50),
    }
    idx = parse.build_indices(hits, {'P1': _meta(['Bacteria', 'Fam', 'Gen'])})
    starts = idx.ctg_coord_starts['ctg1']
    assert starts == sorted(starts), 'the coordinate index must be sorted for bisect'
    assert starts == [100, 500, 900]
    assert [e[0] for e in idx.ctg_coord_index['ctg1']] == starts


def test_build_indices_lineage_map_gives_upstream_lineage():
    hits = {'d0': _hit('d0', 'c', 1, 'E', 'P1', 1, 10, 10)}
    meta = {'P1': _meta(['Bacteria', 'Proteobacteria', 'Enterobacteriaceae', 'Escherichia'])}
    idx = parse.build_indices(hits, meta)
    assert idx.lineages_data['Escherichia'] == 'Bacteria, Proteobacteria, Enterobacteriaceae'
    assert idx.lineages_data['Bacteria'] == ''


def test_build_indices_counts_organism_taxid_collisions():
    # one organism name mapping to two taxids is a metadata inconsistency worth
    # surfacing; the last-seen taxid wins
    hits = {
        'd0': _hit('d0', 'c', 1, 'Ambiguous sp.', 'P1', 1, 10, 10),
        'd1': _hit('d1', 'c', 2, 'Ambiguous sp.', 'P2', 20, 30, 10),
    }
    meta = {'P1': _meta(['Bacteria', 'F', 'G']), 'P2': _meta(['Bacteria', 'F', 'G'])}
    idx = parse.build_indices(hits, meta)
    assert idx.num_organism_taxid_collisions == 1


# ---- metadata format detection (extracted from main) -----------------------

def test_detect_metadata_format_honours_an_explicit_choice(tmp_path):
    # an explicit --metadata_format is never overridden by sniffing
    p = tmp_path / 'db.sql'; p.write_text('not really sqlite')
    assert parse.detect_metadata_format(str(p), 'tsv') == 'tsv'


def test_detect_metadata_format_by_extension(tmp_path):
    assert parse.detect_metadata_format(str(tmp_path / 'x.sql')) == 'uniprot_sql'
    assert parse.detect_metadata_format(str(tmp_path / 'x.tsv')) == 'tsv'
    assert parse.detect_metadata_format(str(tmp_path / 'x.txt')) == 'tsv'



def test_detect_metadata_format_recognises_gzipped_names(tmp_path):
    """Audit 2026-11-01 M3: a gzipped TSV fell through to the sqlite probe and
    then to the .dat parser, which crashed with SwissProtParserError."""
    import gzip
    p = tmp_path / 'meta.tsv.gz'
    with gzip.open(str(p), 'wt') as fo:
        fo.write('id\ttaxonomy_id\torganism\torganism_classification\tsequence_length\n'
                 f'X\t100\tE. coli\t{";".join(_ECO_LINEAGE)}\t80\n')
    assert parse.detect_metadata_format(str(p)) == 'tsv'
    assert parse.load_metadata(str(p), 'tsv', {'X'})['X']['taxonomy_id'] == 100
    assert parse.detect_metadata_format(str(tmp_path / 'x.txt.gz')) == 'tsv'
    assert parse.detect_metadata_format(str(tmp_path / 'x.dat.gz')) == 'uniprot_dat'


def test_gzip_in_place_matches_the_file_to_its_name(tmp_path):
    import gzip
    from alienist import global_functions as gf
    p = tmp_path / 'a.blast.gz'
    p.write_text('row\n')
    gf.gzip_in_place(str(p))
    assert gf.is_gzip_file(str(p)) and gzip.open(str(p), 'rt').read() == 'row\n'
    gf.gzip_in_place(str(p))          # already gzip: left alone, not double-compressed
    assert gzip.open(str(p), 'rt').read() == 'row\n'


def test_detect_metadata_format_sniffs_a_real_sqlite_file(tmp_path):
    import sqlite3
    p = tmp_path / 'meta.dat'          # deliberately the wrong extension
    conn = sqlite3.connect(str(p)); conn.execute('CREATE TABLE uniprot (entry_name TEXT)')
    conn.commit(); conn.close()
    assert parse.detect_metadata_format(str(p)) == 'uniprot_sql'


def test_detect_metadata_format_falls_back_to_dat(tmp_path):
    p = tmp_path / 'meta.dat'; p.write_text('ID   TEST_ENTRY   Reviewed;  100 AA.\n//\n')
    assert parse.detect_metadata_format(str(p)) == 'uniprot_dat'


# ---- subject-ID collection (extracted from main) ---------------------------

def _aln_line(rname):
    return '\t'.join(map(str, ['ctg1', rname, 99.0, 10, 0, 0, 1, 30, 1, 10,
                               1e-9, 50.0, '+', 'M' * 10, 'M' * 10]))


def test_collect_subject_ids_splits_uniprot_style_headers(tmp_path):
    p = tmp_path / 'aln.blast'
    p.write_text('\n'.join([_aln_line('sp|Q9HI70|NDRZ_THEAC'),
                            _aln_line('sp|P00811|AMPC_ECOLI')]) + '\n')
    assert parse.collect_subject_ids(str(p)) == {'NDRZ_THEAC', 'AMPC_ECOLI'}


def test_collect_subject_ids_keeps_whole_header_when_asked(tmp_path):
    # --do_not_split_id, for custom databases whose headers contain '|'
    p = tmp_path / 'aln.blast'
    p.write_text(_aln_line('my|custom|id') + '\n')
    assert parse.collect_subject_ids(str(p), do_not_split_id=True) == {'my|custom|id'}


def test_collect_subject_ids_raises_on_a_malformed_line(tmp_path):
    # it raises rather than returning a CLI exit code from library depth
    p = tmp_path / 'aln.blast'
    p.write_text('too\tfew\tcolumns\n')
    with pytest.raises(parse.DiamondFormatError):
        parse.collect_subject_ids(str(p))


def test_collect_subject_ids_skips_blank_lines(tmp_path):
    p = tmp_path / 'aln.blast'
    p.write_text(_aln_line('sp|X|A_B') + '\n\n' + _aln_line('sp|Y|C_D') + '\n')
    assert parse.collect_subject_ids(str(p)) == {'A_B', 'C_D'}


# ---- metadata loaders (extracted from main) --------------------------------
#
# All three formats now load through one dispatcher. The .dat path in particular
# had no direct test: the suite only ever fed .dat to uniprot_to_sqlite and then
# handed parse the resulting .sql.

_ECO_LINEAGE = ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                'Enterobacterales', 'Enterobacteriaceae', 'Escherichia']


def _write_tsv_metadata(path, rows):
    header = _synth.META_HEADER
    path.write_text('\n'.join([header] + rows) + '\n')


def test_load_metadata_tsv_loads_only_the_requested_ids(tmp_path):
    p = tmp_path / 'meta.tsv'
    _write_tsv_metadata(p, [
        f'WANTED\t100\tE. coli\t{";".join(_ECO_LINEAGE)}\t80',
        'IGNORED\t200\tB. subtilis\tBacteria;Firmicutes;Bacillus\t40',
    ])
    data = parse.load_metadata(str(p), 'tsv', {'WANTED'})
    assert set(data) == {'WANTED'}
    assert data['WANTED']['taxonomy_id'] == 100
    assert data['WANTED']['organism_classification'] == _ECO_LINEAGE


def test_load_metadata_tsv_missing_columns_raises(tmp_path):
    # previously a `return 1` from inside the loader -- a CLI exit code produced
    # by library-depth logic
    p = tmp_path / 'bad.tsv'
    p.write_text('id\torganism\n' 'X\tE. coli\n')
    with pytest.raises(parse.MetadataError, match='missing required columns'):
        parse.load_metadata(str(p), 'tsv', {'X'})


def test_load_metadata_dat_reads_the_native_uniprot_format(tmp_path):
    from test_uniprot_to_sqlite import _write_dat
    p = tmp_path / 'meta.dat'
    _write_dat(p)
    data = parse.load_metadata(str(p), 'uniprot_dat', {'HOSTP'})
    assert set(data) == {'HOSTP'}
    assert data['HOSTP']['taxonomy_id'] == 562
    assert data['HOSTP']['organism_classification'][-1] == 'Escherichia'
    assert data['HOSTP']['sequence_length'] == 80


def test_load_metadata_sql_reads_a_built_database(tmp_path):
    import subprocess
    import sys as _sys
    from test_uniprot_to_sqlite import _write_dat
    dat = tmp_path / 'meta.dat'; _write_dat(dat)
    sql = tmp_path / 'meta.sql'
    r = subprocess.run([_sys.executable, '-m', 'alienist.uniprot_to_sqlite',
                        '-i', str(dat), '-o', str(sql)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-2000:]
    data = parse.load_metadata(str(sql), 'uniprot_sql', {'HOSTP', 'FOREIGNP'})
    assert set(data) == {'HOSTP', 'FOREIGNP'}
    assert data['FOREIGNP']['organism_classification'][-1] == 'Bacillus'


def test_load_metadata_rejects_an_unknown_format(tmp_path):
    with pytest.raises(parse.MetadataError, match='unknown metadata format'):
        parse.load_metadata(str(tmp_path / 'x'), 'parquet', set())


# ---- parse_diamond_hits (extracted from main) ------------------------------

def _aln_row(rname, qstart=1, qend=30, alen=10, ident=99.0, strand='+', qseq='M'*10, rseq='M'*10):
    return '\t'.join(map(str, ['ctg1', rname, ident, alen, 0, 0, qstart, qend, 1, 10,
                               1e-9, 50.0, strand, qseq, rseq]))


_META = {'A_B': {'taxonomy_id': 1, 'organism': 'E. coli', 'sequence_length': 100,
                 'organism_classification': ['Bacteria', 'Fam', 'Gen'], 'entry_name': 'A_B'}}


def test_parse_diamond_hits_builds_entries(tmp_path):
    p = tmp_path / 'aln.blast'; p.write_text(_aln_row('sp|X|A_B') + '\n')
    hits = parse.parse_diamond_hits(str(p), _META)
    assert len(hits) == 1
    entry = next(iter(hits.values()))
    assert entry['qname'] == 'ctg1' and entry['sID'] == 'A_B'
    assert entry['qcoords'] == [1, 30]


def test_parse_diamond_hits_normalises_minus_strand(tmp_path):
    # DIAMOND reports qstart > qend on the minus strand; coordinates are swapped
    # to ascending and the gapped sequences reversed to match
    p = tmp_path / 'aln.blast'
    p.write_text(_aln_row('sp|X|A_B', qstart=30, qend=1, strand='-', qseq='ABC', rseq='DEF') + '\n')
    entry = next(iter(parse.parse_diamond_hits(str(p), _META).values()))
    assert entry['qcoords'] == [1, 30] and entry['strand'] == '-'
    assert entry['qseq'] == 'CBA' and entry['rseq'] == 'FED'


def test_parse_diamond_hits_skips_rows_absent_from_the_metadata(tmp_path):
    p = tmp_path / 'aln.blast'
    p.write_text('\n'.join([_aln_row('sp|X|A_B'), _aln_row('sp|Y|GHOST')]) + '\n')
    assert len(parse.parse_diamond_hits(str(p), _META)) == 1


def test_parse_diamond_hits_skips_zero_length_alignments(tmp_path):
    # alen == 0 would divide by zero when computing the alignment fraction
    p = tmp_path / 'aln.blast'
    p.write_text(_aln_row('sp|X|A_B', alen=0) + '\n')
    assert parse.parse_diamond_hits(str(p), _META) == {}


def test_parse_diamond_hits_caps_repeated_warnings(tmp_path, capsys):
    p = tmp_path / 'aln.blast'
    p.write_text('\n'.join(_aln_row(f'sp|X|GHOST{i}') for i in range(30)) + '\n')
    parse.parse_diamond_hits(str(p), _META, warn_cap=3)
    out = capsys.readouterr().out
    assert out.count('did not find swissprot ID') <= 3
    assert '30 alignment line(s) had subject IDs absent' in out


def test_parse_diamond_hits_raises_on_a_malformed_line(tmp_path):
    p = tmp_path / 'aln.blast'; p.write_text('bad\tline\n')
    with pytest.raises(parse.DiamondFormatError):
        parse.parse_diamond_hits(str(p), _META)


# ---- run summary rendering (extracted from main) ---------------------------

def test_render_run_summary_reports_the_headline_counts():
    text = parse.render_run_summary(
        output_basename='sample', num_contigs=3,
        summary_organism_numBP={'Escherichia coli': 5000, 'Bacillus subtilis': 200},
        summary_organism_contigs={'Escherichia coli': {'c1', 'c2'},
                                  'Bacillus subtilis': {'c3'}},
        summary_num_conflict_contigs=1,
        summary_assignment_confidence=[(5000, 'Escherichia coli', 'genus', 'high')],
        summary_insertions=[], summary_foreign_regions=[])
    assert 'Alienist summary for "sample"' in text
    assert 'Contigs analysed:        3' in text
    assert 'Total assigned bp:       5200' in text
    assert '1 contig(s) with >1 family/genus' in text
    # the dominant organism leads, with its confidence and resolved rank
    assert 'Escherichia coli' in text and 'high confidence' in text


def test_render_run_summary_ranks_insertions_by_confidence():
    text = parse.render_run_summary(
        output_basename='s', num_contigs=1, summary_organism_numBP={'E': 100},
        summary_organism_contigs={'E': {'c1'}}, summary_num_conflict_contigs=0,
        summary_assignment_confidence=[(100, 'E', 'genus', 'high')],
        summary_insertions=[
            {'contig': 'c1', 'ins_name': 'WEAK', 'ins_site': 'H', 'coords': (1, 10),
             'confidence': 0.3, 'call': 'low', 'foreign': True, 'mobility': ''},
            {'contig': 'c1', 'ins_name': 'STRONG', 'ins_site': 'H', 'coords': (20, 30),
             'confidence': 0.9, 'call': 'high', 'foreign': True, 'mobility': ''},
        ],
        summary_foreign_regions=[])
    assert text.index('STRONG') < text.index('WEAK'), 'insertions must rank by confidence'


# ---- build_assignment_outputs (extracted from main) ------------------------
#
# The four analytical structures below used to be computed as a SIDE EFFECT of
# writing three TSVs, so nothing downstream of them -- notably the foreign-region
# caller -- could be reached without producing files. These tests write nothing.

def _assignment_fixture():
    """One contig, host plus a cross-family donor, as the assignment stage leaves it."""
    eco = {'organism_classification': ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                                       'Enterobacterales', 'Enterobacteriaceae', 'Escherichia']}
    bac = {'organism_classification': ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales',
                                       'Bacillaceae', 'Bacillus']}
    hits = {
        'd0': {'idx': 'd0', 'qname': 'ctg1', 'taxid': 1, 'organism': 'E. coli',
               'sID': 'HOSTP', 'qcoords': [1, 360], 'ident_protein': 99.0,
               'numBP_aligned_noGaps': 360, 'strand': '+', 'alen': 120,
               'r_aln_frac': 1.0, 'perc_ident': 99.0},
    }
    ctx = parse.ParseContext(
        hits=hits, identity_key='ident_protein', expected_ident=90, min_donor_ident=90,
        lca_margin=2.0, taxids_sID_entry={1: eco, 2: bac},
        taxids_numBP_tot={1: 360, 2: 120}, taxid2organism={1: 'E. coli', 2: 'B. subtilis'},
        taxonomy_db=None)
    assignments = {'ctg1': {
        'winners': {1: 0},
        'winners_data': {1: {'winner': 1, 'ranges': {'ctg1': [[1, 360]]}, 'numBP': 360,
                             'diamond_idxs': {'d0'}, 'lca_lineage': ['Bacteria'],
                             'num_tied_candidates': 1, 'tied_taxids': [1]}},
        'iterations_organisms': {0: 1},
        'INS_large_identified': [], 'INS_large': [], 'INS_short': [],
        'DEL_short': [], 'DEL_large': [],
    }}
    lineages = {'Escherichia': 'Bacteria, Proteobacteria', 'Bacillus': 'Bacteria, Firmicutes'}
    return ctx, assignments, lineages


def test_build_assignment_outputs_returns_rows_without_writing_files():
    ctx, assignments, lineages = _assignment_fixture()
    out = parse.build_assignment_outputs(ctx, assignments, lineages, {}, {}, {}, 'family')

    assert out.query_columns[0] == 'query'
    assert len(out.query_rows) == 1
    row = dict(zip(out.query_columns, out.query_rows[0]))
    assert row['query'] == 'ctg1'
    assert row['family'] == 'Enterobacteriaceae'
    assert row['genus'] == 'Escherichia'
    assert int(row['numBP_uniq']) == 360


def test_build_assignment_outputs_records_the_contig_host_and_extent():
    # the foreign-region caller damps its taxonomy signal by these, and they were
    # previously only observable by parsing the TSVs back
    ctx, assignments, lineages = _assignment_fixture()
    out = parse.build_assignment_outputs(ctx, assignments, lineages, {}, {}, {}, 'family')

    assert out.ctg_host_info['ctg1']['family'] == 'Enterobacteriaceae'
    assert out.ctg_host_info['ctg1']['confidence'] == 'high'      # 99% identity
    assert out.ctg_extent['ctg1'] == (1, 360)
    assert out.genome_family_numBP['Enterobacteriaceae'] == 360


def test_build_assignment_outputs_feeds_the_summary_accumulators():
    ctx, assignments, lineages = _assignment_fixture()
    out = parse.build_assignment_outputs(ctx, assignments, lineages, {}, {}, {}, 'family')
    assert out.summary_organism_numBP['E. coli'] == 360
    assert out.summary_organism_contigs['E. coli'] == {'ctg1'}
    assert out.summary_num_conflict_contigs == 0
    assert out.conflict_rows == []                # one family only


def test_donor_tie_is_broken_deterministically(tmp_path):
    """Two donors tying exactly must resolve the same way regardless of scan order.

    Two strains of one protein routinely align identically over a short insert.
    The winner used to be whichever the candidate scan reached first, so it
    flipped when the scan was bounded on the left for performance -- changing the
    reported donor on real data (HSLU_FRATN -> HSLU_FRATW on the benchmark) with
    no test noticing, because no fixture had a tie.
    """
    import csv
    eco = _synth.ECOLI_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    host = '\t'.join(map(str, ['ctg1', 'HOSTP', 99.0, 120, 0, 1, 1, 360, 1, 80,
                               1e-50, 200.0, '+', hq, hr]))
    donors = [
        '\t'.join(map(str, ['ctg1', d, 100.0, 40, 0, 0, 121, 240, 1, 40,
                            1e-40, 150.0, '+', 'F' * 40, 'F' * 40]))
        for d in ('DONOR_B', 'DONOR_A')          # deliberately not alphabetical
    ]
    meta_rows = [_synth.META_HEADER,
                 f'HOSTP\t100\tHost\t{eco}\t80',
                 f'DONOR_A\t200\tForeign A\t{bac}\t40',
                 f'DONOR_B\t201\tForeign B\t{bac}\t40']

    picked = []
    for order in (donors, list(reversed(donors))):
        d = tmp_path / ('o' + str(len(picked)))
        d.mkdir()
        (d / 'aln.blast').write_text('\n'.join([host] + order) + '\n')
        (d / 'meta.tsv').write_text('\n'.join(meta_rows) + '\n')
        out = d / 'out'
        assert parse.main(['-i', str(d / 'aln.blast'), '-s', str(d / 'meta.tsv'),
                           '-o', str(out), '-b', 'x', '--metadata_format', 'tsv']) == 0
        rows = list(csv.DictReader(open(out / 'x.ins.tsv'), delimiter='\t'))
        picked.append(rows[0]['ins_name'])

    assert picked[0] == picked[1], f'tie broken by input order: {picked}'
    assert picked[0] == 'DONOR_A', 'ties resolve to the lexicographically smaller subject ID'


# ---- TSV loader: malformed rows must be counted, not crash (audit step 3) ----

def test_load_metadata_tsv_short_rows_are_skipped_when_id_is_not_first(tmp_path, capsys):
    # with `id` in a later column, a row with fewer fields than that index used to
    # raise an uncaught IndexError before the guarded block was reached
    p = tmp_path / 'meta.tsv'
    p.write_text('\n'.join([
        'taxonomy_id\torganism\tid\torganism_classification\tsequence_length',
        f'100\tE. coli\tWANTED\t{";".join(_ECO_LINEAGE)}\t80',
        '200',                                   # one field only
        '300\tB. subtilis',                      # id column absent
        '400\tShort\tSHORTP',                    # id present, lineage/length absent
        '',                                      # blank line
    ]) + '\n')
    data = parse.load_metadata(str(p), 'tsv', {'WANTED', 'SHORTP'})
    assert set(data) == {'WANTED'}
    assert 'skipped 3 malformed' in capsys.readouterr().out


def test_load_metadata_tsv_blank_lines_are_not_counted_as_malformed(tmp_path, capsys):
    p = tmp_path / 'meta.tsv'
    _write_tsv_metadata(p, [
        f'WANTED\t100\tE. coli\t{";".join(_ECO_LINEAGE)}\t80',
        '',
        '',
    ])
    data = parse.load_metadata(str(p), 'tsv', {'WANTED'})
    assert set(data) == {'WANTED'}
    assert 'malformed' not in capsys.readouterr().out


def test_load_metadata_sql_closes_the_connection_on_a_broken_database(tmp_path):
    # a file that is not an SQLite database: the loader must raise MetadataError (which
    # main() reports as one line), keep the sqlite error as its cause, and must not
    # leave the connection open behind the exception
    import sqlite3
    p = tmp_path / 'broken.sql'
    p.write_text('this is not a database')
    opened = []
    real_connect = sqlite3.connect

    class _Spy:
        def __init__(self, conn):
            self._c = conn; self.closed = False
        def cursor(self):
            return self._c.cursor()
        def close(self):
            self.closed = True; self._c.close()

    def spy_connect(path, *a, **k):
        spy = _Spy(real_connect(path, *a, **k)); opened.append(spy); return spy

    import alienist.parse as parse_mod
    orig = parse_mod.sqlite3.connect
    parse_mod.sqlite3.connect = spy_connect
    try:
        with pytest.raises(parse.MetadataError) as exc:
            parse.load_metadata(str(p), 'uniprot_sql', {'X'})
        assert isinstance(exc.value.__cause__, sqlite3.DatabaseError)
    finally:
        parse_mod.sqlite3.connect = orig
    assert opened and all(s.closed for s in opened)
# ---- worker failures name the contig (audit step 5) --------------------------

def test_contig_assignment_error_names_the_contig_and_survives_pickling():
    import pickle
    err = parse.ContigAssignmentError('ctg_007', 'KeyError: 42')
    assert 'ctg_007' in str(err) and 'KeyError: 42' in str(err)
    back = pickle.loads(pickle.dumps(err))   # it has to cross a process boundary
    assert back.ctg == 'ctg_007' and str(back) == str(err)


def test_assign_winners_guarded_wraps_an_arbitrary_worker_exception(monkeypatch):
    from types import SimpleNamespace
    def boom(*_a, **_k):
        raise KeyError('missing taxid')
    monkeypatch.setattr(parse, 'get_winner', boom)
    ctx = SimpleNamespace(expected_ident=90, min_donor_ident=90)
    with pytest.raises(parse.ContigAssignmentError) as info:
        parse._assign_winners_guarded(ctx, 'contig_A', {1, 2})
    assert info.value.ctg == 'contig_A'
    assert isinstance(info.value.__cause__, KeyError)


def test_pool_task_reports_the_contig_when_the_worker_context_is_unusable(monkeypatch):
    # the pool entry point reads the per-worker context; a failure inside it
    # must still come back labelled with the contig
    monkeypatch.setattr(parse, '_WORKER_CTX', None, raising=False)
    with pytest.raises(parse.ContigAssignmentError, match="contig 'ctgX'"):
        parse._assign_winners_task(('ctgX', {1}))


# ---- parse.main stage functions (audit 2026-10-12, section 3.3) ---------------

def test_validate_inputs_reports_the_first_missing_path_and_creates_the_output_dir(tmp_path):
    db = tmp_path / 'meta.tsv'; db.write_text('')
    aln = tmp_path / 'aln.blast'; aln.write_text('')
    out = tmp_path / 'out' / 'nested'
    assert parse.validate_inputs(str(db), str(aln), str(out), None) is None
    assert out.is_dir(), 'the output directory is created up front'
    assert 'taxdump' in parse.validate_inputs(str(db), str(aln), str(out), str(tmp_path / 'no_taxdump'))
    assert 'database file' in parse.validate_inputs(str(tmp_path / 'missing'), str(aln), str(out), None)
    assert 'diamond alignment file' in parse.validate_inputs(str(db), str(tmp_path / 'missing'), str(out), None)
    blocker = tmp_path / 'file_not_dir'; blocker.write_text('')
    assert 'output directory' in parse.validate_inputs(str(db), str(aln), str(blocker / 'x'), None)


def test_load_query_sequences_keeps_the_last_duplicate_and_says_so(tmp_path, capsys):
    fa = tmp_path / 'q.fasta'
    fa.write_text('>a\nACGT\n>b\nGGGG\n>a\nTTTT\n')
    seqs = parse.load_query_sequences(str(fa))
    assert {k: str(v) for k, v in seqs.items()} == {'a': 'TTTT', 'b': 'GGGG'}
    assert '1 duplicate sequence ID' in capsys.readouterr().out
    assert parse.load_query_sequences(None) == {}
    assert parse.load_query_sequences(str(tmp_path / 'absent.fasta')) == {}
    assert 'GC content analysis will be skipped' in capsys.readouterr().out


def test_assign_contigs_sequential_preserves_input_order(monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(parse, '_assign_winners_guarded', lambda ctx, ctg, idxs: (ctg, {'n': len(idxs)}))
    ctx = SimpleNamespace()
    assignments, mode = parse.assign_contigs(ctx, {'z': {1, 2}, 'a': {3}}, 1)
    assert mode == 'sequential'
    assert list(assignments) == ['z', 'a'] and assignments['z'] == {'n': 2}


def test_load_query_sequences_reads_a_gzipped_fasta(tmp_path):
    """B3: align accepted .fasta.gz; parse --query died with UnicodeDecodeError."""
    import gzip
    fa = tmp_path / 'q.fasta.gz'
    with gzip.open(str(fa), 'wt') as fo:
        fo.write('>c1\nACGTACGT\n>c2\nGGCC\n')
    seqs = parse.load_query_sequences(str(fa))
    assert {k: str(v) for k, v in seqs.items()} == {'c1': 'ACGTACGT', 'c2': 'GGCC'}


def test_load_metadata_dat_duplicate_entry_is_a_metadata_error(tmp_path):
    """B4: the loader returned the integer 1, which main() took for the metadata
    dict and died on with a TypeError traceback."""
    from test_uniprot_to_sqlite import _write_dat
    p = tmp_path / 'meta.dat'
    _write_dat(p)
    text = p.read_text()
    p.write_text(text + text)      # the same entry twice
    with pytest.raises(parse.MetadataError, match='duplicate entry_name'):
        parse.load_metadata(str(p), 'uniprot_dat', {'HOSTP'})


def test_extra_metadata_fills_in_ids_the_main_metadata_lacks(tmp_path):
    """Audit 2026-11-01 H4: the final parse of `screen --fast_metadata` reads an
    alignment with subjects from two databases that name proteins differently."""
    import subprocess, sys
    main_meta = tmp_path / 'main.tsv'
    _write_tsv_metadata(main_meta, [f'HOSTP\t100\tE. coli\t{";".join(_ECO_LINEAGE)}\t80'])
    extra = tmp_path / 'extra.tsv'
    _write_tsv_metadata(extra, [f'UniRef90_X\t100\tE. coli\t{";".join(_ECO_LINEAGE)}\t80',
                                'HOSTP\t999\tOverridden\tA;B\t80'])
    row = ['ctg1', 'UniRef90_X', '99', '80', '0', '0', '1', '240', '1', '80', '1e-50', '200', '+',
           'M' * 80, 'M' * 80]
    row2 = ['ctg1', 'sp|P1|HOSTP', '99', '80', '0', '0', '301', '540', '1', '80', '1e-50', '200', '+',
            'M' * 80, 'M' * 80]
    aln = tmp_path / 'aln.blast'
    aln.write_text('\t'.join(row) + '\n' + '\t'.join(row2) + '\n')
    out = tmp_path / 'out'
    base = [sys.executable, '-m', 'alienist.parse', '-i', str(aln), '-s', str(main_meta),
            '-o', str(out), '-b', 'x', '--metadata_format', 'tsv']
    r = subprocess.run(base + ['--extra_metadata', str(extra)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert 'not find swissprot ID' not in r.stdout, r.stdout
    query = (out / 'x.query.tsv').read_text()
    assert 'Overridden' not in query          # the main metadata's entry wins
    r = subprocess.run(base + ['--extra_metadata', str(tmp_path / 'absent.tsv')],
                       capture_output=True, text=True)
    assert r.returncode == 1 and 'extra metadata' in r.stdout


def test_a_rerun_removes_optional_outputs_it_does_not_write(tmp_path):
    import os
    """Audit 2026-11-01 M2: optional outputs from an earlier run into the same
    folder were left in place and read by report/classify as current."""
    out = lambda suffix: str(tmp_path / ('x' + suffix))
    for suffix in ('.ins_regions.tsv', '.composition.tsv', '.foreign_regions.tsv',
                   '.region_taxonomy.tsv', '.ins.tsv'):
        open(out(suffix), 'w').write('old\n')
    removed = parse.remove_stale_outputs(out, {'.ins_regions.tsv': False, '.composition.tsv': True,
                                               '.foreign_regions.tsv': False,
                                               '.region_taxonomy.tsv': False})
    assert sorted(os.path.basename(p) for p in removed) == [
        'x.foreign_regions.tsv', 'x.ins_regions.tsv', 'x.region_taxonomy.tsv']
    assert os.path.exists(out('.composition.tsv')) and os.path.exists(out('.ins.tsv'))


def test_parse_rerun_without_the_scan_drops_the_old_composition_and_regions(tmp_path):
    import subprocess, sys
    meta = tmp_path / 'm.tsv'
    _write_tsv_metadata(meta, [f'HOSTP\t100\tE. coli\t{";".join(_ECO_LINEAGE)}\t80'])
    row = ['ctg1', 'HOSTP', '99', '80', '0', '0', '1', '240', '1', '80', '1e-50', '200', '+',
           'M' * 80, 'M' * 80]
    aln = tmp_path / 'aln.blast'; aln.write_text('\t'.join(row) + '\n')
    od = tmp_path / 'out'; od.mkdir()
    for suffix in ('.composition.tsv', '.foreign_regions.tsv', '.region_taxonomy.tsv'):
        (od / ('x' + suffix)).write_text('stale\n')
    r = subprocess.run([sys.executable, '-m', 'alienist.parse', '-i', str(aln), '-s', str(meta),
                        '-o', str(od), '-b', 'x', '--metadata_format', 'tsv', '--no_foreign_regions'],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert not (od / 'x.composition.tsv').exists()       # no --query: no scan this run
    assert not (od / 'x.foreign_regions.tsv').exists()
    assert not (od / 'x.region_taxonomy.tsv').exists()


def test_ins_regions_are_written_once_per_span(tmp_path):
    """Audit 2026-11-01 L10: each host HSP spanning an insert wrote it again, and
    screen re-aligned and appended every copy."""
    data = {'c1': {'INS_large': [{'qspan': (100, 300)}, {'qspan': (100, 300)},
                                 {'qspan': (500, 700)}]}}
    path = tmp_path / 'x.ins_regions.tsv'
    parse.write_ins_regions(str(path), data)
    assert path.read_text().splitlines() == ['contig\tstart\tend', 'c1\t100\t300', 'c1\t500\t700']


def test_a_gzipped_copy_of_the_alignment_keeps_its_provenance(tmp_path):
    """Audit 2026-11-01 L6: gzipping an alignment made its sidecar "stale"
    (checksum of the compressed bytes)."""
    import gzip, json
    from alienist import provenance
    aln = tmp_path / 'aln.blast'
    aln.write_text('row\n')
    (tmp_path / 'aln.blast.align_info.json').write_text(json.dumps(
        {'alignment_output': provenance.file_provenance(str(aln)), 'diamond_version': '2.1'}))
    gz = tmp_path / 'aln.blast.gz'
    with gzip.open(str(gz), 'wt') as fo:
        fo.write('row\n')
    _inp, info, status, detail = parse.alignment_provenance(str(gz))
    assert info and status == 'matched', (status, detail)
    with gzip.open(str(gz), 'wt') as fo:
        fo.write('edited\n')
    assert parse.alignment_provenance(str(gz))[2] == 'stale'


# ---- deterministic tie-breaking ---------------------------------------------

def _tied_ctx(entries):
    lineages = {t: {'organism_classification': ['Bacteria', 'Francisellaceae', 'Francisella']}
                for t in (1, 2, 3)}
    return _ctx(entries, numbp={1: 100, 2: 100, 3: 100}, lineages=lineages)


@pytest.mark.parametrize('order', [(1, 2, 3), (3, 2, 1), (2, 3, 1), (2, 1, 3)])
def test_get_winner_exact_tie_does_not_depend_on_alignment_order(order):
    # Three taxa with identical protein count, identity and mapped bp. DIAMOND's row
    # order varies between runs, so the winner (and the reported strain) must not.
    entries = {f'd{t}': _entry(f'd{t}', t, 1, 300, 95.0) for t in order}
    win = parse.get_winner(_tied_ctx(entries), list(entries), expected_ident=90)
    assert win['winner'] == 1
    assert win['tied_taxids'] == [1, 2, 3]
    assert win['num_tied_candidates'] == 3


def test_get_winner_mean_identity_is_independent_of_hit_order():
    # Both taxa have the same three identities; summation order must not matter.
    idents = [90.1, 90.2, 99.9]
    a = {f'a{i}': _entry(f'a{i}', 1, 1 + 400 * i, 300 + 400 * i, v) for i, v in enumerate(idents)}
    b = {f'b{i}': _entry(f'b{i}', 2, 1 + 400 * i, 300 + 400 * i, v)
         for i, v in enumerate(reversed(idents))}
    for entries in ({**a, **b}, {**b, **a}):
        win = parse.get_winner(_tied_ctx(entries), list(entries), expected_ident=90)
        assert win['winner'] == 1


def test_host_codon_reference_does_not_depend_on_alignment_order():
    # Each hit alone exceeds the codon cap, so only the first one visited is counted.
    # Which one is first must follow coordinates, not the order of the alignment file.
    n = 210_000
    seq = {'ctg': 'AAA' * n + 'CCC' * n}
    def hit(qname, a, b, rname):
        return {'qname': qname, 'qcoords': [a, b], 'strand': '+', 'rname': rname}
    h_a, h_c = hit('ctg', 1, 3 * n, 'ra'), hit('ctg', 3 * n + 1, 6 * n, 'rc')
    ref1 = parse.build_host_codon_reference({0: h_a, 1: h_c}, seq)
    ref2 = parse.build_host_codon_reference({0: h_c, 1: h_a}, seq)
    assert ref1 == ref2


# ---- helpers of build_assignment_outputs: unresolved families --------------------

def test_conflict_features_skip_an_unresolved_family_with_no_lineage():
    # no lineage, so no evidence of a second organism: not a "conflict" with the host
    host = {'family': 'Francisellaceae', 'lineage': ['Bacteria', 'Francisellaceae', 'Francisella']}
    assert parse._conflict_features('c', host, {}, {'Francisellaceae': [[1, 50]], 'no_fam': [[60, 90]]}) == []


def test_conflict_features_keep_a_resolved_family_with_no_lineage():
    # the skip is for an unresolved family only: a named family differs from the host
    host = {'family': 'Francisellaceae', 'lineage': ['Bacteria', 'Francisellaceae', 'Francisella']}
    features = parse._conflict_features('c', host, {}, {'Bacillaceae': [[60, 90]]})
    assert [(f['start'], f['end'], f['donor_family'], f['tax_distance']) for f in features] == [
        (60, 90, 'Bacillaceae', None)]


class _NoDivergence:
    """A taxdump that does not contain the taxid: divergence_rank returns None."""
    def divergence_rank(self, _a, _b):
        return None


def test_foreign_flag_taxid_absent_from_taxdump_uses_families_differ():
    # an unresolved donor family whose lineage is an ancestor of the host's is not
    # foreign; a plain string comparison of the two family names would call it foreign
    from types import SimpleNamespace
    ctx = SimpleNamespace(taxonomy_db=_NoDivergence())
    host_lineage = ['Bacteria', 'Proteobacteria', 'Francisellaceae', 'Francisella']
    is_foreign, rank = parse._insertion_foreign_flag(
        ctx, 1, 2, 'no_fam', 'Francisellaceae', ['Bacteria', 'Proteobacteria'], host_lineage, 'family')
    assert (is_foreign, rank) == (False, '')


def test_foreign_flag_taxid_absent_from_taxdump_still_calls_a_different_family():
    # failing open: adding a taxdump must not reduce sensitivity
    from types import SimpleNamespace
    ctx = SimpleNamespace(taxonomy_db=_NoDivergence())
    is_foreign, _rank = parse._insertion_foreign_flag(
        ctx, 1, 2, 'Bacillaceae', 'Francisellaceae',
        ['Bacteria', 'Firmicutes', 'Bacillaceae'], ['Bacteria', 'Proteobacteria', 'Francisellaceae'], 'family')
    assert is_foreign is True


# ---- a lowered --min_donor_identity displacing the host --------------------------

def _query_row(name, iteration, bp):
    row = [''] * len(parse.QUERY_COLUMNS)
    row[parse.QUERY_COLUMNS.index('name')] = name
    row[parse.QUERY_COLUMNS.index('assignment_iteration')] = iteration
    row[parse.QUERY_COLUMNS.index('numBP_uniq')] = bp
    return row


# the example assembly at --min_donor_identity 50: E. coli never wins a first iteration
_DISPLACED = [_query_row('Francisella tularensis', 0, 169369), _query_row('Francisella tularensis', 1, 1186),
              _query_row('Escherichia coli', 1, 300000), _query_row('Escherichia coli', 2, 296618)]


def test_dominant_admitted_as_donor_is_named():
    assert parse.dominant_organism_admitted_as_donor(_DISPLACED, 90, 50) == 'Escherichia coli'


def test_dominant_admitted_as_donor_not_named_when_the_host_stays_largest():
    rows = [_query_row('Francisella tularensis', 0, 169369), _query_row('Pseudomonas aeruginosa', 1, 60000)]
    assert parse.dominant_organism_admitted_as_donor(rows, 90, 70) is None


def test_dominant_admitted_as_donor_needs_a_lowered_threshold():
    # at the default a later winner met --expected_ident too, so no warning applies
    assert parse.dominant_organism_admitted_as_donor(_DISPLACED, 90, 90) is None


def test_dominant_admitted_as_donor_with_no_rows():
    assert parse.dominant_organism_admitted_as_donor([], 90, 50) is None


def test_summary_carries_the_donor_dominant_warning():
    args = ('x', 1, {'Escherichia coli': 10}, {'Escherichia coli': {'c'}}, 0,
            [(10, 'Escherichia coli', 'genus', 'high')], [], [])
    assert 'Warning' not in parse.render_run_summary(*args)
    text = parse.render_run_summary(*args, donor_dominant='Escherichia coli')
    assert 'Warning: "Escherichia coli"' in text
    assert '--min_donor_identity' in text
