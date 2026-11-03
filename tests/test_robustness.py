"""Tier 3 robustness hardening: input validation, missing-binary guards, and
softened fatal paths. No DIAMOND required (binary guards are exercised by hiding PATH).
"""

import os
import subprocess
import sys

import pytest

from alienist import align as align_mod
import _synth


# ---- align query FASTA validation -----------------------------------------

def test_validate_query_fasta_empty(tmp_path):
    p = tmp_path / 'empty.fasta'; p.write_text('')
    assert align_mod._validate_query_fasta(str(p)) == 'query FASTA is empty'


def test_validate_query_fasta_headerless(tmp_path):
    p = tmp_path / 'noheader.fasta'; p.write_text('ACGTACGTACGT\nACGTACGT\n')
    assert 'no ">" header' in align_mod._validate_query_fasta(str(p))


def test_validate_query_fasta_rejects_an_empty_record_after_the_sampled_prefix(tmp_path):
    # DIAMOND fails on a zero-length record with only "Missing fields in input line";
    # the record can be anywhere in the file, well past the sampled prefix
    p = tmp_path / 'late_empty.fasta'
    p.write_text(''.join(f'>c{i}\n' + 'ACGT' * 5000 + '\n' for i in range(20)) + '>late_empty\n>last\n' + 'ACGT' * 10 + '\n')
    msg = align_mod._validate_query_fasta(str(p))
    assert 'late_empty' in msg and 'no sequence' in msg


def test_validate_query_fasta_rejects_a_trailing_empty_record_and_counts_them(tmp_path):
    p = tmp_path / 'trailing.fasta'
    p.write_text('>a\nACGTACGT\n>b\n\n  \n>c\nACGT\n>d\n')   # b (blank lines only) and d (at EOF)
    msg = align_mod._validate_query_fasta(str(p))
    assert '2 record' in msg and "'b'" in msg and "'d'" in msg


def test_validate_query_fasta_empty_record_check_reads_gzip(tmp_path):
    import gzip
    p = tmp_path / 'e.fasta.gz'
    with gzip.open(p, 'wt') as fo:
        fo.write('>a\nACGTACGT\n>b\n')
    assert "'b'" in align_mod._validate_query_fasta(str(p))


def test_validate_query_fasta_accepts_multiline_records(tmp_path):
    p = tmp_path / 'ml.fasta'
    p.write_text('>a\nACGT\nACGT\n>b desc\nACGT\n')
    assert align_mod._validate_query_fasta(str(p)) is None


def test_validate_query_fasta_nucleotide_ok(tmp_path):
    p = tmp_path / 'ok.fasta'; p.write_text('>c1\n' + 'ACGT' * 100 + '\n')
    assert align_mod._validate_query_fasta(str(p)) is None


def test_validate_query_fasta_protein_warns(tmp_path, caplog):
    p = tmp_path / 'prot.fasta'; p.write_text('>p1\n' + 'MKLVWYEQ' * 50 + '\n')
    import logging
    with caplog.at_level(logging.WARNING):
        assert align_mod._validate_query_fasta(str(p)) is None
    assert any('nucleotide' in r.message for r in caplog.records)


def _run(mod, args, hide_diamond=False):
    env = dict(os.environ)
    if hide_diamond:
        env['PATH'] = ''
    return subprocess.run([sys.executable, '-m', mod, *args],
                          capture_output=True, text=True, env=env)


def test_align_rejects_empty_query(tmp_path):
    q = tmp_path / 'q.fasta'; q.write_text('')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    r = _run('alienist.align', ['-q', str(q), '-d', str(d), '-o', str(tmp_path / 'o')])
    assert r.returncode == 1 and 'empty' in (r.stdout + r.stderr)


# ---- missing DIAMOND binary guards ----------------------------------------

def test_build_missing_diamond_returns_nonzero(tmp_path):
    faa = tmp_path / 'p.faa'; faa.write_text('>P\nMKLV\n')
    r = _run('alienist.build', ['-i', str(faa), '-o', str(tmp_path / 'db.dmnd')],
             hide_diamond=True)
    assert r.returncode == 1 and 'DIAMOND not found' in (r.stdout + r.stderr)


def test_cluster_missing_diamond_returns_nonzero(tmp_path):
    faa = tmp_path / 'p.faa'; faa.write_text('>P\nMKLV\n')
    r = _run('alienist.cluster', ['-i', str(faa), '-o', str(tmp_path / 'rep.dmnd')],
             hide_diamond=True)
    assert r.returncode == 1 and 'DIAMOND not found' in (r.stdout + r.stderr)


# ---- softened fatal path: partial metadata is a warning, not an abort ------

def test_parse_continues_when_some_subject_ids_missing_from_metadata(tmp_path):
    import alienist.parse as parse
    eco = _synth.ECOLI_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    blast = tmp_path / 'aln.blast'
    rows = [
        '\t'.join(map(str, ['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', hq, hr])),
        '\t'.join(map(str, ['ctg1', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40])),
        # a hit to a subject ID that is NOT in the metadata below
        '\t'.join(map(str, ['ctg1', 'GHOSTP', 95.0, 30, 0, 0, 400, 490, 1, 30, 1e-30, 120.0, '+', 'G' * 30, 'G' * 30])),
    ]
    blast.write_text('\n'.join(rows) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t100\tHost\t{eco}\t80',
        f'FOREIGNP\t200\tForeign\t{bac}\t40',
    ]) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 0                      # missing ID is skipped, not fatal
    import csv as _csv
    ins = list(_csv.DictReader(open(out / 'x.ins.tsv'), delimiter='\t'))
    # checked in the ins_name column, not anywhere in the file: FOREIGNP also
    # appears as a target name, so a substring search cannot tell them apart
    assert any(r['ins_name'] == 'FOREIGNP' for r in ins)


def test_parse_threads_gt_one_runs(tmp_path):
    # --threads>1 must complete cleanly AND take the branch the platform expects.
    # Accepting either branch (as this test used to) means a pool bug on one
    # platform is invisible because the other legitimately differs.
    import json
    import sys as _sys
    import alienist.parse as parse
    eco = _synth.ECOLI_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join([
        '\t'.join(map(str, ['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', hq, hr])),
        '\t'.join(map(str, ['ctg1', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40])),
    ]) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t100\tHost\t{eco}\t80', f'FOREIGNP\t200\tForeign\t{bac}\t40']) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv', '--threads', '2'])
    assert rc == 0
    ri = json.loads((out / 'x.run_info.json').read_text())
    if _sys.platform == 'darwin':
        # fork after BioPython/sqlite is unreliable here, so macOS uses spawn --
        # viable since the worker takes an explicit ParseContext rather than
        # inheriting module globals. Pin the branch rather than accepting either.
        assert ri['execution_mode'] == 'spawn x2', ri['execution_mode']
    else:
        assert ri['execution_mode'] == 'fork x2', ri['execution_mode']


def test_parse_output_is_identical_with_and_without_workers(tmp_path):
    # Runs everywhere now: fork on Linux, spawn on macOS. It used to be skipped on
    # macOS because parse ignored --threads there, so a worker that dropped a
    # contig, lost an insertion or reordered a file would ship undetected on the
    # platform this is most often developed on. It also exercises the in-process
    # spawn path, where the child re-imports the parent's __main__ (pytest).
    import alienist.parse as parse
    eco = _synth.ECOLI_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    rows = []
    for n in range(1, 5):          # several contigs so the work actually splits
        rows.append('\t'.join(map(str, [f'ctg{n}', 'HOSTP', 70.0, 120, 0, 1, 1, 360,
                                        1, 80, 1e-50, 200.0, '+', hq, hr])))
        rows.append('\t'.join(map(str, [f'ctg{n}', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240,
                                        1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40])))
    blast = tmp_path / 'aln.blast'; blast.write_text('\n'.join(rows) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t100\tHost\t{eco}\t80', f'FOREIGNP\t200\tForeign\t{bac}\t40']) + '\n')

    produced = {}
    for threads in ('1', '2'):
        out = tmp_path / f'out{threads}'
        assert parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                           '--metadata_format', 'tsv', '--threads', threads]) == 0
        produced[threads] = {p.name: p.read_bytes() for p in sorted(out.iterdir())
                             if p.is_file() and p.name != 'x.run_info.json'}
    assert produced['1'] == produced['2'], \
        'parse output must not depend on the number of worker processes'


# ---- tiling feature guard --------------------------------------------------

def test_tiling_guard_fatal_when_overlap_ge_tile():
    fatal, warns = align_mod.tiling_feature_guard(500, 500)
    assert fatal is not None and warns == []
    fatal, _ = align_mod.tiling_feature_guard(500, 600)
    assert fatal is not None


def test_tiling_guard_warns_small_overlap():
    fatal, warns = align_mod.tiling_feature_guard(50000, 1000)
    assert fatal is None
    text = ' '.join(warns)
    assert 'up to the overlap (1000 bp)' in text          # states the guarantee
    assert 'recommended' in text                           # flags the small overlap


def test_tiling_guard_large_overlap_only_states_guarantee():
    fatal, warns = align_mod.tiling_feature_guard(50000, 8000)
    assert fatal is None
    assert len(warns) == 1 and '8000 bp' in warns[0]       # guarantee only, no recommendation flag


# ---- target-site duplication reported end-to-end ---------------------------

def test_ins_tsv_reports_flanking_direct_repeat(tmp_path):
    import alienist.parse as parse
    from alienist import global_functions as gf
    eco = _synth.ECOLI_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join([
        '\t'.join(map(str, ['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', hq, hr])),
        # donor element occupies query 121..240
        '\t'.join(map(str, ['ctg1', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40])),
    ]) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t100\tHost\t{eco}\t80', f'FOREIGNP\t200\tForeign\t{bac}\t40']) + '\n')
    # query FASTA with a 5 bp target-site duplication flanking the element [121, 240].
    # Use non-periodic DNA (a periodic background would be correctly rejected as a
    # pseudo-TSD), then plant the same repeat immediately 5' and 3' of the element.
    from _synth import random_dna
    seq = list(random_dna(4242, 400, gc=0.5))
    tsd = 'GTCAG'
    seq[115:120] = list(tsd)                  # immediately 5' of position 121
    seq[240:245] = list(tsd)                  # immediately 3' of position 240
    genome = tmp_path / 'genome.fasta'
    genome.write_text('>ctg1\n' + ''.join(seq) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv', '--query', str(genome)])
    assert rc == 0
    rows = gf.read_tsv(str(out / 'x.ins.tsv'))
    foreign = [r for r in rows if r['ins_name'] == 'FOREIGNP']
    assert foreign, 'foreign insertion not detected'
    assert 'flank_direct_repeat' in foreign[0]
    assert int(foreign[0]['flank_direct_repeat']) == 5


# ---- adaptive tiling (--tile auto) -----------------------------------------

def test_choose_tiling_skips_when_all_contigs_fit():
    assert align_mod.choose_tiling([]) == (None, None)
    assert align_mod.choose_tiling([1000, 40000, 50000]) == (None, None)   # max <= tile


def test_choose_tiling_tiles_long_contigs():
    tile, overlap = align_mod.choose_tiling([2_000_000, 300_000])
    assert tile == align_mod._TILE_AUTO_SIZE and overlap == align_mod._TILE_AUTO_OVERLAP


def test_align_rejects_bad_tile_value(tmp_path):
    q = tmp_path / 'q.fasta'; q.write_text('>c\n' + 'ACGT' * 100 + '\n')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    r = _run('alienist.align', ['-q', str(q), '-d', str(d), '-o', str(tmp_path / 'o'),
                                 '--tile', 'notanumber'])
    assert r.returncode == 1 and 'integer or "auto"' in (r.stdout + r.stderr)


# ---- codon-usage bias reported end-to-end ----------------------------------

def test_ins_tsv_reports_codon_bias(tmp_path):
    import alienist.parse as parse
    from alienist import global_functions as gf
    eco = _synth.ECOLI_LINEAGE
    bac = _synth.BACILLUS_LINEAGE
    # host gene with an 80-codon reference gap (a 240 bp insert -> >= min_codons)
    hq = 'M' * 40 + 'L' * 80 + 'M' * 40
    hr = 'M' * 40 + '-' * 80 + 'M' * 40
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join([
        '\t'.join(map(str, ['ctg1', 'HOSTP', 70.0, 160, 0, 1, 1, 480, 1, 160, 1e-50, 200.0, '+', hq, hr])),
        '\t'.join(map(str, ['ctg1', 'FOREIGNP', 100.0, 80, 0, 0, 121, 360, 1, 80, 1e-40, 150.0, '+', 'L' * 80, 'L' * 80])),
    ]) + '\n')
    meta = tmp_path / 'metadata.tsv'
    meta.write_text('\n'.join([
        _synth.META_HEADER,
        f'HOSTP\t100\tHost\t{eco}\t160', f'FOREIGNP\t200\tForeign\t{bac}\t80']) + '\n')
    # host regions use Leu codon CTG, the insert uses Leu codon TTA -> a codon-usage
    # difference the metric must pick up (same amino acid, different synonymous codon)
    seq = ['CTG'] * 40 + ['TTA'] * 80 + ['CTG'] * 40      # 480 bp, 160 codons
    genome = tmp_path / 'genome.fasta'
    genome.write_text('>ctg1\n' + ''.join(seq) + 'AAAA\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv', '--query', str(genome)])
    assert rc == 0
    rows = gf.read_tsv(str(out / 'x.ins.tsv'))
    foreign = [r for r in rows if r['ins_name'] == 'FOREIGNP']
    assert foreign, 'insertion not detected'
    cb = foreign[0]['codon_bias']
    assert cb != '', 'codon_bias not populated'
    assert 0.0 < float(cb) <= 1.0


# ---- tiling argument validation --------------------------------------------

def test_align_rejects_tile_zero(tmp_path):
    q = tmp_path / 'q.fasta'; q.write_text('>c1\n' + 'ACGT' * 100 + '\n')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    r = _run('alienist.align', ['-q', str(q), '-d', str(d), '-o', str(tmp_path / 'o'),
                                '--tile', '0'])
    assert r.returncode == 1 and 'positive integer' in (r.stdout + r.stderr)


def test_tiling_guard_rejects_negative_overlap():
    # a negative overlap makes the step exceed the tile, leaving unaligned gaps
    fatal, _ = align_mod.tiling_feature_guard(50000, -100)
    assert fatal is not None and 'non-negative' in fatal


def test_tile_auto_does_not_override_an_explicit_overlap(tmp_path, monkeypatch, caplog):
    # --tile auto used to reassign tile_overlap unconditionally, silently
    # discarding a value the user chose for their largest expected feature
    import logging
    from alienist import align as align_mod
    q = tmp_path / 'q.fasta'
    q.write_text('>c1\n' + 'ACGT' * 30000 + '\n')      # long enough that auto tiles
    db = tmp_path / 'db.dmnd'; db.write_text('x')
    out = tmp_path / 'out.blast'

    def fake_run(cmd, **kwargs):
        # DIAMOND writes to whatever --out names (the per-tile file when tiling);
        # other calls (e.g. `diamond version` for provenance) have no --out
        if '--out' in cmd:
            open(cmd[cmd.index('--out') + 1], 'w').close()
        class R:
            returncode = 0
            stdout = 'diamond version 2.1.9'
            stderr = ''
        return R()

    monkeypatch.setattr(align_mod.subprocess, 'run', fake_run)
    monkeypatch.setattr(align_mod.shutil, 'which', lambda name: '/usr/bin/diamond')
    with caplog.at_level(logging.WARNING, logger='alienist.align'):
        rc = align_mod.main(['-q', str(q), '-d', str(db), '-o', str(out),
                             '--tile', 'auto', '--tile_overlap', '9000'])
    assert rc == 0
    assert any('keeping the explicit --tile_overlap 9000' in r.message
               for r in caplog.records), [r.message for r in caplog.records]


def test_screen_rejects_a_bad_foreign_rank_threshold():
    # a typo used to survive the entire fast pass and only fail when parse ran
    from alienist import screen as screen_mod
    with pytest.raises(SystemExit):
        screen_mod.build_parser().parse_args(
            ['-q', 'q', '-d', 'd', '-s', 's', '-o', 'o',
             '--foreign_rank_threshold', 'familly'])


# ---- numeric option range validation --------------------------------------
# Bare `type=int`/`type=float` accepted any value: `--composition_step 0` crashed
# inside the composition scan and `--threads 0` silently ran sequentially. The
# validators in cli_args reject these at the command line.

@pytest.mark.parametrize('mod,args,flag,value', [
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--threads', '0'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--threads', '-2'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--composition_step', '0'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--composition_window', '-5'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--composition_fdr', '0'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--composition_fdr', '1.5'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--expected_ident', '150'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--min_donor_identity', '-1'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--lca_margin', '-0.5'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--min_ins_del_size', '-1'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--region_merge_gap', '-1'),
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--composition_zthreshold', 'nan'),
    ('alienist.screen', ['-q', 'a', '-d', 'b', '-s', 'c', '-o', 'd'], '--threads', '0'),
    ('alienist.screen', ['-q', 'a', '-d', 'b', '-s', 'c', '-o', 'd'], '--parse_threads', '0'),
    ('alienist.screen', ['-q', 'a', '-d', 'b', '-s', 'c', '-o', 'd'], '--composition_step', '0'),
    ('alienist.screen', ['-q', 'a', '-d', 'b', '-s', 'c', '-o', 'd'], '--region_padding', '-10'),
    ('alienist.screen', ['-q', 'a', '-d', 'b', '-s', 'c', '-o', 'd'], '--fast_max_target_seqs', '-1'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--threads', '0'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--evalue', '0'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--evalue', '-1e-5'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--max_target_seqs', '-1'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--min_identity', '101'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--block_size', '0'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--index_chunks', '0'),
    ('alienist.build', ['-i', 'a', '-o', 'b'], '--threads', '0'),
    ('alienist.cluster', ['-i', 'a', '-o', 'b'], '--approx_id', '120'),
    ('alienist.cluster', ['-i', 'a', '-o', 'b'], '--threads', '-1'),
    ('alienist.download', ['swissprot'], '--threads', '0'),
    ('alienist.classify', ['-i', 'a', '-q', 'b', '--sourmash_db', 'c'], '--ksize', '0'),
    ('alienist.classify', ['-i', 'a', '-q', 'b', '--sourmash_db', 'c'], '--scaled', '-5'),
    ('alienist.classify', ['-i', 'a', '-q', 'b', '--sourmash_db', 'c'], '--merge_gap', '-1'),
])
def test_numeric_option_out_of_range_is_rejected_at_the_command_line(mod, args, flag, value):
    r = _run(mod, [*args, flag, value])
    assert r.returncode == 2, (r.stdout, r.stderr)
    assert flag in r.stderr and ('must be' in r.stderr or 'expected' in r.stderr), r.stderr


@pytest.mark.parametrize('mod,args,flag,value', [
    ('alienist.parse', ['-i', 'a', '-s', 'b', '-o', 'c'], '--threads', 'two'),
    ('alienist.align', ['-q', 'a', '-d', 'b', '-o', 'c'], '--evalue', 'small'),
])
def test_numeric_option_non_numeric_is_rejected(mod, args, flag, value):
    r = _run(mod, [*args, flag, value])
    assert r.returncode == 2 and flag in r.stderr, r.stderr


def test_numeric_option_boundaries_are_accepted():
    # the boundaries themselves must parse: 0 and 100 percent, fdr exactly 1,
    # merge gap 0, max_target_seqs 0 (exhaustive)
    from alienist import cli_args
    assert cli_args.percent('0') == 0 and cli_args.percent('100') == 100
    assert cli_args.unit_interval('1') == 1
    assert cli_args.non_negative_int('0') == 0
    assert cli_args.positive_int('1') == 1
    assert cli_args.positive_float('1e-300') > 0
    assert cli_args.non_negative_float('0') == 0


def test_composition_anomalies_rejects_non_positive_step():
    # the library function guards itself too: a zero step raised a bare
    # ValueError from range(), and a negative one an IndexError
    from alienist import global_functions as gf
    with pytest.raises(ValueError, match='positive'):
        gf.composition_anomalies('ACGT' * 5000, window=1000, step=0)
    with pytest.raises(ValueError, match='positive'):
        gf.composition_anomalies('ACGT' * 5000, window=1000, step=-5)


def test_align_reports_an_empty_fasta_header_instead_of_a_traceback(tmp_path):
    """B10: a bare '>' raised IndexError from _read_fasta under --tile."""
    import pytest
    from alienist import align
    fa = tmp_path / 'q.fasta'
    fa.write_text('>\nACGT\n')
    with pytest.raises(ValueError, match='empty FASTA header on line 1'):
        align._read_fasta(str(fa))
