"""Failure-path hardening: crashes, silent failures, and false failures.

Covers the audit fixes for: cluster silently rebuilding on a bad --db, classify
swallowing sourmash errors, screen ignoring the sensitive-pass exit code and
reusing stale intermediates, build/align rejecting a database DIAMOND actually
built (implicit .dmnd suffix), align misreporting a zero-hit run, parse crash
paths (empty lineages, zero-length alignments, malformed TSV metadata rows,
taxdump-resolved genus names absent from every metadata lineage), and
run-to-run determinism. No DIAMOND required.
"""

import csv
import os
import subprocess
import sys
import zipfile

import pytest

from alienist import cluster as cluster_mod
from alienist import classify as classify_mod
from alienist import screen as screen_mod
from alienist import align as align_mod
from alienist import global_functions as gf
import alienist.parse as parse

import _synth
from _synth import write_taxdump

ECO = _synth.ECOLI_LINEAGE
BAC = _synth.BACILLUS_LINEAGE

META_HEADER = _synth.META_HEADER


def _host_rows():
    """A host HSP with a 120 nt unidentified gap plus the foreign donor inside it."""
    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    return [
        '\t'.join(map(str, ['ctg1', 'HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', hq, hr])),
        '\t'.join(map(str, ['ctg1', 'FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40])),
    ]


# ---- cluster: a typo'd --db must not trigger a silent full rebuild ---------

def test_cluster_missing_db_errors_before_any_rebuild(tmp_path):
    faa = tmp_path / 'p.faa'; faa.write_text('>P\nMKLV\n')
    rc = cluster_mod.main(['-i', str(faa), '-o', str(tmp_path / 'rep.dmnd'),
                           '--db', str(tmp_path / 'nonexistent.dmnd')])
    assert rc == 1


# ---- classify: sourmash failures must be loud ------------------------------

class _Fake:
    def __init__(self, returncode=0, stdout='', stderr=''):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def _fake_sourmash(prefetch, multigather=None):
    """A subprocess.run standing in for sourmash, with the given search results.
    A successful prefetch saves one candidate signature."""
    def fake_run(cmd, **kwargs):
        if cmd[1] == 'sketch':
            with open(cmd[cmd.index('-o') + 1], 'w') as fo:
                fo.write('[]')
            return _Fake(0)
        if cmd[1] == 'sig':
            return _Fake(0, stdout='signature: ctg1:1-100\nmd5: abc123\n')
        if cmd[1] == 'prefetch':
            if prefetch.returncode == 0:
                with zipfile.ZipFile(cmd[cmd.index('--save-matches') + 1], 'w') as zf:
                    zf.writestr('signatures/abc123.sig.gz', '')
            return prefetch
        if cmd[1] == 'multigather' and multigather is not None:
            return multigather
        raise AssertionError(f'unexpected command: {cmd}')
    return fake_run


def test_classify_multigather_failure_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(classify_mod.subprocess, 'run', _fake_sourmash(
        _Fake(0), _Fake(1, stderr='ERROR: ksize 31 not found in database')))
    with pytest.raises(RuntimeError, match='multigather failed'):
        classify_mod.classify_regions([('ctg1', 1, 100, 'x')], {'ctg1': 'ACGT' * 50},
                                      [str(tmp_path / 'db.zip')], min_len=0)


def test_classify_prefetch_failure_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(classify_mod.subprocess, 'run', _fake_sourmash(
        _Fake(1, stderr='ERROR: ksize 31 not found in database')))
    with pytest.raises(RuntimeError, match='prefetch failed'):
        classify_mod.classify_regions([('ctg1', 1, 100, 'x')], {'ctg1': 'ACGT' * 50},
                                      [str(tmp_path / 'db.zip')], min_len=0)


def test_classify_sketch_failure_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(classify_mod.subprocess, 'run',
                        lambda cmd, **kw: _Fake(2, stderr='boom'))
    with pytest.raises(RuntimeError, match='sketch failed'):
        classify_mod.classify_regions([('ctg1', 1, 100, 'x')], {'ctg1': 'ACGT' * 50},
                                      [str(tmp_path / 'db.zip')], min_len=0)


# ---- screen: stale intermediates and sensitive-pass failures ---------------

def _screen_inputs(tmp_path):
    q = tmp_path / 'q.fasta'; q.write_text('>ctg1\n' + 'ACGT' * 30 + '\n')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    s = tmp_path / 'meta.tsv'; s.write_text(META_HEADER + '\n')
    out = tmp_path / 'out'
    return q, d, s, out


def test_screen_removes_stale_intermediates_before_running(tmp_path, monkeypatch):
    q, d, s, out = _screen_inputs(tmp_path)
    workdir = out / 'out_screen_work'
    workdir.mkdir(parents=True)
    stale_pass2 = workdir / 'pass2.blast'; stale_pass2.write_text('stale\n')
    stale_merged = workdir / 'merged.blast'; stale_merged.write_text('stale\n')

    # fail at the first align call: the stale files must already be gone by then
    monkeypatch.setattr(screen_mod, '_run_module', lambda m, a: _Fake(1))
    rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)])
    assert rc == 1
    assert not stale_pass2.exists()
    assert not stale_merged.exists()


def test_screen_fails_when_sensitive_pass_fails(tmp_path, monkeypatch):
    q, d, s, out = _screen_inputs(tmp_path)
    calls = []

    def fake_run_module(module, module_args):
        calls.append((module, list(module_args)))
        if module == 'align' and len([c for c in calls if c[0] == 'align']) == 1:
            with open(module_args[module_args.index('-o') + 1], 'w') as fo:
                fo.write('')  # fast pass: empty but present
            return _Fake(0)
        if module == 'parse':
            outdir = module_args[module_args.index('-o') + 1]
            os.makedirs(outdir, exist_ok=True)
            with open(os.path.join(outdir, 'p1.ins_regions.tsv'), 'w') as fo:
                fo.write('contig\tstart\tend\n')
                fo.write('ctg1\t5\t50\n')
            return _Fake(0)
        # second align call: the sensitive pass fails
        return _Fake(1)

    monkeypatch.setattr(screen_mod, '_run_module', fake_run_module)
    rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)])
    assert rc == 1
    assert len([c for c in calls if c[0] == 'align']) == 2


# ---- build/align: DIAMOND's implicit .dmnd suffix --------------------------

def test_resolve_dmnd_path(tmp_path):
    db = tmp_path / 'mydb.dmnd'; db.write_text('x')
    assert gf.resolve_dmnd_path(str(db)) == str(db)
    assert gf.resolve_dmnd_path(str(tmp_path / 'mydb')) == str(db)
    assert gf.resolve_dmnd_path(str(tmp_path / 'other')) is None


def test_align_accepts_database_without_dmnd_suffix(tmp_path, monkeypatch):
    q = tmp_path / 'q.fasta'; q.write_text('>c1\n' + 'ACGT' * 100 + '\n')
    db = tmp_path / 'mydb.dmnd'; db.write_text('x')
    outp = tmp_path / 'aln.blast'

    def fake_run(cmd, **kwargs):
        with open(outp, 'w') as fo:
            fo.write('')  # DIAMOND exits 0 with an empty (zero-hit) output
        return _Fake(0)

    monkeypatch.setattr(align_mod.subprocess, 'run', fake_run)
    monkeypatch.setattr(align_mod.shutil, 'which', lambda name: '/usr/bin/diamond')
    # database given WITHOUT the .dmnd suffix, and a zero-hit run: both must succeed
    rc = align_mod.main(['-q', str(q), '-d', str(tmp_path / 'mydb'), '-o', str(outp)])
    assert rc == 0
    assert outp.exists() and outp.stat().st_size == 0


# ---- parse: crash paths ----------------------------------------------------

def test_parse_survives_empty_lineage_in_tsv_metadata(tmp_path):
    blast = tmp_path / 'aln.blast'
    blast.write_text('\t'.join(map(str, ['ctg1', 'EMPTYP', 98.0, 40, 0, 0, 1, 120, 1, 40,
                                         1e-40, 150.0, '+', 'E' * 40, 'E' * 40])) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, 'EMPTYP\t300\tMystery organism\t\t40']) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 0
    query_tsv = (out / 'x.query.tsv').read_text()
    assert 'no_genus' in query_tsv


def test_parse_skips_zero_alen_and_malformed_metadata_rows(tmp_path):
    rows = _host_rows() + [
        # alen == 0 would previously die on a ZeroDivisionError
        '\t'.join(map(str, ['ctg1', 'HOSTP', 90.0, 0, 0, 0, 300, 302, 60, 61,
                            1e-5, 20.0, '+', 'M', 'M'])),
        # subject whose metadata row has a non-integer sequence_length
        '\t'.join(map(str, ['ctg1', 'BADLENP', 95.0, 30, 0, 0, 250, 339, 1, 30,
                            1e-30, 120.0, '+', 'G' * 30, 'G' * 30])),
    ]
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(rows) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([
        META_HEADER,
        f'HOSTP\t100\tHost\t{ECO}\t80',
        f'FOREIGNP\t200\tForeign\t{BAC}\t40',
        'BADLENP\t400\tBroken\tBacteria;Somefam;Somegenus\t',   # empty sequence_length
    ]) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 0
    # column-scoped: 'FOREIGNP' also appears in ins_site/target_name, so a whole
    # file substring would pass even if the donor were recorded in the wrong column
    ins = list(csv.DictReader(open(out / 'x.ins.tsv'), delimiter='\t'))
    assert any(r['ins_name'] == 'FOREIGNP' for r in ins), \
        'the valid insertion should still be detected'


def test_parse_survives_taxdump_genus_absent_from_metadata_lineages(tmp_path):
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER,
                               f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')
    # the taxdump resolves taxid 100 to a genus name that appears in NO metadata
    # lineage; the .query.tsv lineage lookup must not crash on it
    taxdump = write_taxdump(str(tmp_path / 'taxdump'), [
        (1, 1, 'no rank', 'root'),
        (2, 1, 'genus', 'Novelgenus'),
        (3, 1, 'genus', 'Othergenus'),
        (100, 2, 'species', 'Host'),
        (200, 3, 'species', 'Foreign'),
    ])
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv', '--taxdump', taxdump])
    assert rc == 0
    assert 'Novelgenus' in (out / 'x.query.tsv').read_text()


def test_parse_rejects_the_removed_ident_query_strategy():
    """The ident_query strategy was never implemented.

    It required a query-length map that the assembly workflow never populates, so
    every identity it computed was negative. It used to be an accepted argparse
    choice guarded by a runtime error; the choice itself is now gone, so argparse
    rejects it before any work happens.
    """
    import alienist.parse as parse_mod
    with pytest.raises(SystemExit):
        parse_mod.build_parser().parse_args(
            ['-i', 'x.blast', '-s', 'm.tsv', '-o', 'out', '--identity_key', 'ident_query'])


def test_parse_caps_missing_id_warnings(tmp_path, capsys):
    # 30 hits to unknown subjects must not print 30 warning pairs
    rows = _host_rows()
    for i in range(30):
        rows.append('\t'.join(map(str, ['ctg1', f'GHOST{i}', 95.0, 30, 0, 0, 250, 339,
                                        1, 30, 1e-30, 120.0, '+', 'G' * 30, 'G' * 30])))
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(rows) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(tmp_path / 'out'),
                     '-b', 'x', '--metadata_format', 'tsv'])
    captured = capsys.readouterr().out
    assert rc == 0
    assert captured.count('did not find swissprot ID') <= 10
    assert '30 alignment line(s) had subject IDs absent' in captured


# ---- determinism across hash seeds -----------------------------------------

def test_parse_outputs_identical_across_hash_seeds(tmp_path):
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')

    outputs = {}
    for seed in ('0', '4242'):
        outdir = tmp_path / f'out{seed}'
        env = dict(os.environ, PYTHONHASHSEED=seed)
        r = subprocess.run([sys.executable, '-m', 'alienist.parse', '-i', str(blast),
                            '-s', str(meta), '-o', str(outdir), '-b', 'x',
                            '--metadata_format', 'tsv'],
                           capture_output=True, text=True, env=env)
        assert r.returncode == 0, r.stdout + r.stderr
        # compare every file produced, not a hand-picked few: .foreign_regions.tsv
        # is the primary output and is sorted by a float with ties broken by
        # insertion order, so it is the most likely to be seed-sensitive
        outputs[seed] = {p.name: p.read_bytes()
                         for p in sorted(outdir.iterdir()) if p.is_file()
                         and p.name != 'x.run_info.json'}   # records paths/timing
    assert set(outputs['0']) == set(outputs['4242']), 'different files produced'
    assert outputs['0'] == outputs['4242']


# ---- Phase 6: robustness and ergonomics ------------------------------------

def test_file_provenance_skips_checksum_above_size_cap(tmp_path, monkeypatch):
    from alienist import provenance
    # pin the constant itself: it could be set to 5 MB (silently dropping
    # checksums from every real forensic run) or 500 GB (hours of hashing) and a
    # test that only monkeypatches a size would not notice either
    assert provenance.MAX_CHECKSUM_BYTES == 5 * 1024 ** 3

    big = tmp_path / 'big.sql'; big.write_text('x')
    monkeypatch.setattr(provenance.os.path, 'getsize', lambda p: 10 * 1024 ** 3)
    info = provenance.file_provenance(str(big))
    assert info['sha256'] is None
    assert 'size limit' in info['sha256_skipped_reason']
    assert info['size_bytes'] == 10 * 1024 ** 3


def test_file_provenance_cap_boundary(tmp_path, monkeypatch):
    # exactly at the cap is hashed; one byte over is not
    from alienist import provenance
    f = tmp_path / 'f.sql'; f.write_text('x')
    cap = provenance.MAX_CHECKSUM_BYTES
    monkeypatch.setattr(provenance.os.path, 'getsize', lambda p: cap)
    assert provenance.file_provenance(str(f))['sha256'] is not None
    monkeypatch.setattr(provenance.os.path, 'getsize', lambda p: cap + 1)
    assert provenance.file_provenance(str(f))['sha256'] is None


def test_file_provenance_hashes_small_files(tmp_path):
    from alienist import provenance
    small = tmp_path / 'small.txt'; small.write_text('hello')
    info = provenance.file_provenance(str(small))
    assert info['sha256'] is not None and info['sha256_skipped_reason'] is None


def test_cli_version_flag():
    import alienist
    r = subprocess.run([sys.executable, '-m', 'alienist.alienist', '--version'],
                       capture_output=True, text=True)
    assert r.returncode == 0
    assert alienist.__version__ in (r.stdout + r.stderr)


def test_repeatable_sourmash_db_not_rejected():
    from alienist.alienist import _check_duplicate_arguments
    dups = _check_duplicate_arguments(['--sourmash_db', 'a.zip', '--sourmash_db', 'b.zip',
                                      '-i', 'x'])
    assert dups == []
    # a genuinely duplicated option is still caught
    assert _check_duplicate_arguments(['-i', 'x', '-i', 'y'])


def test_divergence_rank_unclassified_pair_is_unknown(tmp_path):
    from _synth import write_taxdump
    from alienist import taxonomy
    # two taxa whose only ancestors carry no standard rank: divergence must be
    # unknown (None -> callers fail open), not 'same' (which called them native)
    d = write_taxdump(str(tmp_path / 'td'), [
        (1, 1, 'no rank', 'root'),
        (10, 1, 'no rank', 'environmental samples'),
        (11, 10, 'no rank', 'uncultured bug A'),
        (12, 10, 'no rank', 'uncultured bug B'),
    ])
    db = taxonomy.Taxonomy.load(d)
    assert db.divergence_rank(11, 12) is None


def test_calibrate_empty_benchmark_dir_is_an_error(tmp_path):
    from alienist import calibrate as cal2
    rc = cal2.main(['--benchmark_dir', str(tmp_path)])
    assert rc == 1


def test_classify_out_of_range_region_reported(tmp_path, monkeypatch):
    # a region beyond the contig end must be reported, not written as a
    # headerless FASTA record for sourmash to choke on
    def fake_run(cmd, **kwargs):
        raise AssertionError('sourmash must not run for out-of-range-only input')
    monkeypatch.setattr(classify_mod.subprocess, 'run', fake_run)
    results = classify_mod.classify_regions([('ctg1', 500, 900, 'x')],
                                            {'ctg1': 'ACGT' * 25},  # 100 bp contig
                                            ['db.zip'], min_len=0)
    assert results[0]['reason'] == 'out_of_range'


def test_parse_crash_mid_write_leaves_no_truncated_output(tmp_path, monkeypatch):
    # Outputs were written in place: a crash while rendering the summary left a
    # zero-length .summary.txt, and a crash in any TSV writer left a header-only
    # or half-written table that `report`/`classify` would read as complete.
    # Every output now goes through global_functions.atomic_write.
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')
    out = tmp_path / 'out'

    def boom(*_a, **_k):
        raise RuntimeError('simulated crash while rendering the summary')
    monkeypatch.setattr(parse, 'render_run_summary', boom)

    with pytest.raises(RuntimeError, match='simulated crash'):
        parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                    '--metadata_format', 'tsv'])
    names = sorted(p.name for p in out.iterdir())
    assert 'x.summary.txt' not in names, 'no truncated summary may be left behind'
    assert not any('.tmp.' in n for n in names), f'temporary files left behind: {names}'
    # the outputs completed before the crash are whole
    assert 'x.calls.tsv' in names and 'x.query.tsv' in names


def test_sequential_parse_failure_names_the_contig(tmp_path, monkeypatch):
    # end to end on the sequential path: a failure inside the per-contig
    # assignment surfaces as ContigAssignmentError naming the contig. The pool
    # path uses the same wrapper (its fork variant runs in the Linux CI matrix).
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')

    def boom(*_a, **_k):
        raise ZeroDivisionError('synthetic')
    monkeypatch.setattr(parse, 'get_winner', boom)
    with pytest.raises(parse.ContigAssignmentError, match="contig 'ctg1'"):
        parse.main(['-i', str(blast), '-s', str(meta), '-o', str(tmp_path / 'out'), '-b', 'x',
                    '--metadata_format', 'tsv'])


# ---- alignment provenance staleness (audit step 7) ----------------------------

def test_alignment_provenance_status_classification():
    from alienist import provenance as prov
    actual = {'sha256': 'a' * 64, 'size_bytes': 10}
    assert prov.alignment_provenance_status(None, actual)[0] == 'absent'
    assert prov.alignment_provenance_status([], actual)[0] == 'unreadable'
    assert prov.alignment_provenance_status({'alignment_output': {'sha256': 'a' * 64}}, actual)[0] == 'matched'
    assert prov.alignment_provenance_status({'alignment_output': {'sha256': 'b' * 64}}, actual)[0] == 'stale'
    # checksum skipped for size on one side: fall back to the size
    assert prov.alignment_provenance_status({'alignment_output': {'sha256': None, 'size_bytes': 10}}, actual)[0] == 'matched'
    assert prov.alignment_provenance_status({'alignment_output': {'sha256': None, 'size_bytes': 11}}, actual)[0] == 'stale'
    assert prov.alignment_provenance_status({'alignment_output': {}}, actual)[0] == 'unverified'


def _parse_with_sidecar(tmp_path, sidecar_text):
    tmp_path.mkdir(parents=True, exist_ok=True)
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    if sidecar_text is not None:
        (tmp_path / 'aln.blast.align_info.json').write_text(sidecar_text)
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                     '--metadata_format', 'tsv'])
    assert rc == 0
    import json as _json
    return _json.load(open(out / 'x.run_info.json'))


def test_run_info_flags_a_stale_alignment_sidecar(tmp_path, capsys):
    # the sidecar describes a different alignment (regenerated after it was written)
    import json as _json
    stale = _json.dumps({'tool': 'alienist align', 'diamond_version': '2.1.9',
                         'alignment_output': {'sha256': 'f' * 64, 'size_bytes': 1}})
    info = _parse_with_sidecar(tmp_path, stale)
    assert info['alignment_provenance_status'] == 'stale'
    assert info['alignment_provenance']['diamond_version'] == '2.1.9', 'still recorded, but flagged'
    assert 'stale' in capsys.readouterr().err


def test_run_info_marks_a_matching_sidecar_as_matched(tmp_path):
    import hashlib, json as _json
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    digest = hashlib.sha256(blast.read_bytes()).hexdigest()
    good = _json.dumps({'tool': 'alienist align', 'alignment_output': {'sha256': digest}})
    info = _parse_with_sidecar(tmp_path, good)
    assert info['alignment_provenance_status'] == 'matched'


def test_run_info_marks_an_absent_or_unreadable_sidecar(tmp_path, capsys):
    info = _parse_with_sidecar(tmp_path, None)
    assert info['alignment_provenance_status'] == 'absent' and info['alignment_provenance'] is None
    info = _parse_with_sidecar(tmp_path / 'b', '{not json')
    assert info['alignment_provenance_status'] == 'unreadable'
    assert 'could not be read' in capsys.readouterr().err


def test_screen_writes_a_provenance_sidecar_for_the_merged_alignment(tmp_path, monkeypatch):
    # the final parse looked for merged.blast.align_info.json, which nothing
    # wrote, so screen's run_info always carried alignment_provenance: null
    import json as _json
    import os as _os
    q, d, s, out = _screen_inputs(tmp_path)
    seen = {}

    def fake_run_module(module, module_args):
        if module == 'align':
            o = module_args[module_args.index('-o') + 1]
            open(o, 'w').close()
            with open(o + '.align_info.json', 'w') as fo:
                _json.dump({'tool': 'alienist align', 'diamond_version': '2.1.9',
                            'alignment_output': {'sha256': None, 'size_bytes': 0}}, fo)
        elif module == 'parse':
            _os.makedirs(module_args[module_args.index('-o') + 1], exist_ok=True)
            merged = module_args[module_args.index('-i') + 1]
            if merged.endswith('merged.blast'):
                seen['sidecar'] = _json.load(open(merged + '.align_info.json'))
        return _Fake(0)

    monkeypatch.setattr(screen_mod, '_run_module', fake_run_module)
    assert screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)]) == 0
    sidecar = seen['sidecar']
    assert sidecar['tool'] == 'alienist screen'
    assert sidecar['diamond_version'] == '2.1.9'
    assert [p['pass'] for p in sidecar['passes']] == ['fast'], 'no sensitive pass ran'
    assert sidecar['passes'][0]['provenance']['diamond_version'] == '2.1.9'
    assert sidecar['alignment_output']['sha256'] is not None


def test_parse_main_warns_when_the_dominant_organism_came_through_the_donor_threshold(tmp_path, monkeypatch, capsys):
    # through main(), so the message path is exercised, not only the pure helper
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join(_host_rows()) + '\n')
    meta = tmp_path / 'meta.tsv'
    meta.write_text('\n'.join([META_HEADER, f'HOSTP\t100\tHost\t{ECO}\t80',
                               f'FOREIGNP\t200\tForeign\t{BAC}\t40']) + '\n')
    out = tmp_path / 'out'
    monkeypatch.setattr(parse, 'dominant_organism_admitted_as_donor', lambda *a: 'Distant relative')
    assert not parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                           '--metadata_format', 'tsv', '--min_donor_identity', '50'])
    assert 'WARNING: "Distant relative"' in capsys.readouterr().out
    assert 'Warning: "Distant relative"' in (out / 'x.summary.txt').read_text()
