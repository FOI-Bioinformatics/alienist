"""Pure tests for screen's command-line forwarding (no DIAMOND, no subprocess).

screen used to forward almost nothing to align/parse/classify, contradicting the
documentation and making rank-aware foreign calls unreachable through the
recommended workflow. These tests pin the forwarding helpers.
"""

import argparse

import pytest

from alienist import screen as screen_mod


def _args(**overrides):
    # NOTE: this hand-built Namespace cannot track screen's real parser -- when
    # --parse_threads was added, every test using it broke with AttributeError
    # while the real-parser contract tests below kept passing meaningfully.
    # Defaults are seeded from the real parser so new options cannot silently
    # diverge; only the values the tests care about are overridden.
    base = dict(query='q.fasta', database='db.dmnd', fast_database=None,
                metadata='meta.tsv', output='out', basename='b', threads=None,
                fast_sensitivity='fast', sensitive_sensitivity='very-sensitive',
                fast_max_target_seqs=25, sensitive_max_target_seqs=25,
                fast_tile='auto', region_padding=0, metadata_format='auto',
                do_not_split_id=False, keep_intermediate=False, sourmash_db=None,
                no_composition_scan=False, scaled=None, ksize=None,
                taxdump=None, foreign_rank_threshold=None, expected_ident=None,
                min_donor_identity=None, lca_margin=None, min_ins_del_size=None,
                region_merge_gap=None, composition_window=None,
                composition_step=None, composition_fdr=None)
    seeded = vars(screen_mod.build_parser().parse_args(
        ['-q', 'q.fasta', '-d', 'db.dmnd', '-s', 'meta.tsv', '-o', 'out']))
    seeded.update(base)
    seeded.update(overrides)
    return argparse.Namespace(**seeded)


# ---- pass 1: tiling makes the per-query cap per-region ---------------------

def test_pass1_align_tiles_by_default():
    cmd = screen_mod.pass1_align_args(_args(), 'db.dmnd', 'p1.blast')
    assert '--tile' in cmd and cmd[cmd.index('--tile') + 1] == 'auto'
    assert cmd[cmd.index('--max_target_seqs') + 1] == '25'


def test_pass1_align_tile_off():
    cmd = screen_mod.pass1_align_args(_args(fast_tile='off'), 'db.dmnd', 'p1.blast')
    assert '--tile' not in cmd


def test_pass1_align_forwards_threads():
    cmd = screen_mod.pass1_align_args(_args(threads=8), 'db.dmnd', 'p1.blast')
    assert cmd[cmd.index('--threads') + 1] == '8'


# ---- final parse: explicit pass-through ------------------------------------

def test_final_parse_defaults_forward_nothing_extra():
    cmd = screen_mod.final_parse_args(_args(), 'merged.blast')
    for flag in ('--taxdump', '--expected_ident', '--lca_margin', '--threads',
                 '--min_ins_del_size', '--region_merge_gap', '--composition_window'):
        assert flag not in cmd


@pytest.mark.parametrize('name,value,expected', [
    ('taxdump', '/tax', '/tax'),
    ('foreign_rank_threshold', 'order', 'order'),
    ('expected_ident', 85.0, '85.0'),
    ('min_donor_identity', 60.0, '60.0'),
    ('lca_margin', 3.5, '3.5'),
    ('min_ins_del_size', 250, '250'),
    ('region_merge_gap', 2000, '2000'),
    ('composition_window', 4000, '4000'),
    ('composition_step', 1000, '1000'),
    ('composition_fdr', 0.01, '0.01'),
])
def test_final_parse_forwards_each_option(name, value, expected):
    cmd = screen_mod.final_parse_args(_args(**{name: value}), 'merged.blast')
    flag = '--' + name
    assert flag in cmd and cmd[cmd.index(flag) + 1] == expected


def test_diamond_threads_do_not_become_parse_workers():
    # --threads is a DIAMOND setting. parse's --threads forks that many processes
    # after the metadata database is loaded, so forwarding a DIAMOND-sized value
    # (screen --threads 64) could exhaust memory on a large database.
    cmd = screen_mod.final_parse_args(_args(threads=64, parse_threads=None), 'merged.blast')
    assert '--threads' not in cmd


def test_parse_threads_is_forwarded_when_asked_for():
    cmd = screen_mod.final_parse_args(_args(threads=64, parse_threads=4), 'merged.blast')
    assert cmd[cmd.index('--threads') + 1] == '4'


def test_diamond_threads_still_reach_the_alignment_pass():
    cmd = screen_mod.pass1_align_args(_args(threads=64), 'db.dmnd', 'p1.blast')
    assert cmd[cmd.index('--threads') + 1] == '64'


def test_final_parse_keeps_composition_and_roi_flags():
    cmd = screen_mod.final_parse_args(_args(no_composition_scan=True,
                                            sourmash_db=['db.zip']), 'merged.blast')
    assert '--no_composition_scan' in cmd and '--emit_ins_regions' in cmd


# ---- classify: sketch parameters -------------------------------------------

def test_classify_args_forward_scaled_and_ksize():
    cmd = screen_mod.classify_args_for(_args(sourmash_db=['a.zip', 'b.zip'],
                                             scaled=50, ksize=21))
    assert cmd[cmd.index('--scaled') + 1] == '50'
    assert cmd[cmd.index('--ksize') + 1] == '21'
    i = cmd.index('--sourmash_db')
    assert cmd[i + 1:i + 3] == ['a.zip', 'b.zip']


# ---- sourmash requirements checked before the pipeline runs ----------------

def test_screen_checks_sourmash_before_running_anything(tmp_path, monkeypatch):
    q = tmp_path / 'q.fasta'; q.write_text('>c1\nACGT\n')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    s = tmp_path / 'meta.tsv'; s.write_text('id\n')
    db = tmp_path / 'sour.zip'; db.write_text('x')
    monkeypatch.setattr(screen_mod, 'sourmash_available', lambda: False)
    def _no_run(*a, **k):
        raise AssertionError('pipeline must not start when sourmash is missing')
    monkeypatch.setattr(screen_mod, '_run_module', _no_run)
    rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s),
                          '-o', str(tmp_path / 'out'), '--sourmash_db', str(db)])
    assert rc == 1


# ---- real-parser contract (not a hand-built Namespace) ---------------------
#
# The tests above build an argparse.Namespace by hand, so they cannot notice a
# flag being renamed or deleted on EITHER side: screen would raise AttributeError
# at runtime, or forward an option parse rejects with exit code 2, and every one
# of them would still pass. These tests use the real parsers.

def _parse_option_strings(parser):
    out = set()
    for action in parser._actions:
        out.update(action.option_strings)
    return out


def _dests(parser):
    return {a.dest for a in parser._actions}


def test_every_forwarded_option_exists_on_both_parsers():
    from alienist import parse as parse_mod
    screen_dests = _dests(screen_mod.build_parser())
    parse_options = _parse_option_strings(parse_mod.build_parser())
    for name in screen_mod.PASSTHROUGH_PARSE_OPTIONS:
        assert name in screen_dests, f'{name} is forwarded but screen does not define it'
        assert f'--{name}' in parse_options, f'screen forwards --{name} but parse does not accept it'


def test_final_parse_args_runs_on_a_really_parsed_namespace(tmp_path):
    # exercises getattr(args, name) for every forwarded option against a
    # Namespace argparse actually produced
    args = screen_mod.build_parser().parse_args(
        ['-q', 'q.fasta', '-d', 'db.dmnd', '-s', 'meta.tsv', '-o', str(tmp_path),
         '--taxdump', '/tax', '--lca_margin', '3.5'])
    cmd = screen_mod.final_parse_args(args, 'merged.blast')
    assert cmd[cmd.index('--taxdump') + 1] == '/tax'
    assert cmd[cmd.index('--lca_margin') + 1] == '3.5'


def test_forwarded_values_are_accepted_by_parse(tmp_path):
    # the forwarded command must actually parse: catches a type/choices mismatch
    from alienist import parse as parse_mod
    args = screen_mod.build_parser().parse_args(
        ['-q', 'q.fasta', '-d', 'db.dmnd', '-s', 'meta.tsv', '-o', str(tmp_path),
         '--expected_ident', '85', '--composition_fdr', '0.01',
         '--min_ins_del_size', '250', '--foreign_rank_threshold', 'order'])
    cmd = screen_mod.final_parse_args(args, 'merged.blast')
    parsed = parse_mod.build_parser().parse_args(cmd)   # raises SystemExit on drift
    assert parsed.expected_ident == 85.0
    assert parsed.composition_fdr == 0.01
    assert parsed.foreign_rank_threshold == 'order'


# ---- the forwarding list is derived, not hand-maintained -------------------

def test_every_shared_option_is_reachable_from_both_entry_points():
    # the six composition/region options were declared on parse and never copied
    # into screen, so the workflow the docs call thorough could not reach them
    from alienist import cli_args, parse as parse_mod
    screen_dests = {a.dest for a in screen_mod.build_parser()._actions}
    parse_dests = {a.dest for a in parse_mod.build_parser()._actions}
    for name in cli_args.PASSTHROUGH_PARSE_OPTIONS:
        assert name in parse_dests, f'{name} missing from parse'
        assert name in screen_dests, f'{name} missing from screen'


def test_screen_forwards_the_previously_unreachable_options(tmp_path):
    from alienist import cli_args
    args = screen_mod.build_parser().parse_args(
        ['-q', 'q.fasta', '-d', 'db.dmnd', '-s', 'meta.tsv', '-o', str(tmp_path),
         '--composition_background', 'local', '--composition_local_span', '80000',
         '--composition_score', 'dias', '--composition_zthreshold', '2.5',
         '--composition_informative', '--no_foreign_regions'])
    cmd = cli_args.forwarded_parse_args(args)
    assert cmd[cmd.index('--composition_background') + 1] == 'local'
    assert cmd[cmd.index('--composition_local_span') + 1] == '80000'
    assert cmd[cmd.index('--composition_score') + 1] == 'dias'
    assert cmd[cmd.index('--composition_zthreshold') + 1] == '2.5'
    assert '--composition_informative' in cmd     # store_true: forwarded by presence
    assert '--no_foreign_regions' in cmd


def test_unset_options_are_not_forwarded(tmp_path):
    # parse's own defaults must continue to apply to anything screen was not told
    from alienist import cli_args
    args = screen_mod.build_parser().parse_args(
        ['-q', 'q.fasta', '-d', 'db.dmnd', '-s', 'meta.tsv', '-o', str(tmp_path)])
    assert cli_args.forwarded_parse_args(args) == []


def test_documented_forwarding_list_matches_the_code():
    # docs/usage.md names the forwarded options; keep the prose honest
    import os
    from alienist import cli_args
    usage = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                              'docs', 'usage.md')).read()
    section = usage[usage.index('forwards an explicit subset'):][:1500]
    for name in cli_args.PASSTHROUGH_PARSE_OPTIONS:
        assert f'`--{name}`' in section, f'--{name} is forwarded but undocumented in usage.md'


# ---- the sensitive pass ----------------------------------------------------
#
# --sensitive_sensitivity, --sensitive_max_target_seqs and --region_padding were
# consumed inline in main(), so none of them had any coverage.

def test_pass2_uses_the_full_database_and_sensitive_settings(tmp_path):
    args = _args(database='full.dmnd', fast_database='reduced.dmnd',
                 sensitive_sensitivity='ultra-sensitive', sensitive_max_target_seqs=50)
    cmd = screen_mod.pass2_align_args(args, 'regions.fasta', 'p2.blast')
    # the sensitive pass must search the FULL database, not the reduced one the
    # fast pass uses -- that is the whole point of the two-pass design
    assert cmd[cmd.index('-d') + 1] == 'full.dmnd'
    assert cmd[cmd.index('--sensitivity') + 1] == 'ultra-sensitive'
    assert cmd[cmd.index('--max_target_seqs') + 1] == '50'
    assert cmd[cmd.index('-q') + 1] == 'regions.fasta'


def test_pass2_forwards_diamond_threads_but_not_parse_threads():
    cmd = screen_mod.pass2_align_args(_args(threads=8, parse_threads=2), 'r.fasta', 'p2.blast')
    assert cmd[cmd.index('--threads') + 1] == '8'


def test_pass2_omits_threads_when_unset():
    assert '--threads' not in screen_mod.pass2_align_args(_args(threads=None), 'r.fa', 'p2')


def test_region_padding_widens_the_extracted_regions():
    # --region_padding decides how much flanking sequence the sensitive pass sees;
    # it reaches extract_regions rather than a command line, so check it there
    from alienist import global_functions as gf
    seqs = {'ctg1': 'ACGT' * 100}
    plain, _ = gf.extract_regions(seqs, [('ctg1', 100, 200)], padding=0)
    padded, _ = gf.extract_regions(seqs, [('ctg1', 100, 200)], padding=50)
    assert len(padded[0][1]) > len(plain[0][1])
    assert len(padded[0][1]) == len(plain[0][1]) + 100    # 50 either side


# ---- the fast-pass parse (audit 2026-10-12, step 6) -------------------------
#
# The first parse received none of the forwarded options, so the regions it
# emitted for the sensitive pass were chosen at parse's defaults whatever the
# user asked for.

def test_pass1_parse_forwards_the_region_deciding_options():
    from alienist import cli_args
    args = _args(expected_ident=80.0, min_donor_identity=60.0, min_ins_del_size=300,
                 parse_threads=3, composition_fdr=0.01, taxdump='/tax', no_foreign_regions=True)
    cmd = screen_mod.pass1_parse_args(args, 'p1.blast', 'p1dir')
    assert cmd[cmd.index('--expected_ident') + 1] == '80.0'
    assert cmd[cmd.index('--min_donor_identity') + 1] == '60.0'
    assert cmd[cmd.index('--min_ins_del_size') + 1] == '300'
    assert cmd[cmd.index('--threads') + 1] == '3'
    assert '--emit_ins_regions' in cmd and '--no_composition_scan' in cmd
    # final-only options stay out of the fast pass
    for final_only in ('--composition_fdr', '--taxdump', '--no_foreign_regions', '--query'):
        assert final_only not in cmd, final_only
    assert set(cli_args.PASS1_PARSE_OPTIONS) <= set(cli_args.PASSTHROUGH_VALUE_OPTIONS)


def test_pass1_parse_forwards_nothing_extra_by_default():
    cmd = screen_mod.pass1_parse_args(_args(), 'p1.blast', 'p1dir')
    assert cmd == ['-i', 'p1.blast', '-s', 'meta.tsv', '-o', 'p1dir', '-b', 'p1',
                   '--emit_ins_regions', '--no_composition_scan', '--metadata_format', 'auto']


def test_forwarded_parse_args_rejects_an_unknown_stage():
    from alienist import cli_args
    with pytest.raises(ValueError, match='stage'):
        cli_args.forwarded_parse_args(_args(), stage='pass3')


# ---- main(): zero-ROI branch and work-directory lifecycle --------------------

class _Fake:
    def __init__(self, rc):
        self.returncode = rc


def _screen_inputs(tmp_path):
    q = tmp_path / 'q.fasta'; q.write_text('>ctg1\n' + 'ACGT' * 50 + '\n')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    s = tmp_path / 'meta.tsv'; s.write_text('id\n')
    return q, d, s, tmp_path / 'out'


def test_zero_regions_skips_the_sensitive_pass_but_still_runs_the_final_parse(tmp_path, monkeypatch):
    q, d, s, out = _screen_inputs(tmp_path)
    calls = []

    def fake_run_module(module, module_args):
        calls.append((module, list(module_args)))
        if module == 'align':
            open(module_args[module_args.index('-o') + 1], 'w').close()
        elif module == 'parse':
            import os as _os
            _os.makedirs(module_args[module_args.index('-o') + 1], exist_ok=True)
            # the fast-pass parse writes no ins_regions file at all
        return _Fake(0)

    monkeypatch.setattr(screen_mod, '_run_module', fake_run_module)
    rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)])
    assert rc == 0
    assert [m for m, _ in calls] == ['align', 'parse', 'parse'], calls
    final = calls[-1][1]
    assert final[final.index('-i') + 1].endswith('merged.blast')
    assert '--query' in final
    assert not (out / 'out_screen_work').exists(), 'workdir removed after success'


def test_failed_run_removes_the_workdir_unless_kept(tmp_path, monkeypatch):
    q, d, s, out = _screen_inputs(tmp_path)
    monkeypatch.setattr(screen_mod, '_run_module', lambda m, a: _Fake(1))
    rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)])
    assert rc == 1
    assert not (out / 'out_screen_work').exists(), 'a failed run used to leave the workdir behind'

    rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out), '--keep_intermediate'])
    assert rc == 1
    assert (out / 'out_screen_work').is_dir()


def test_regions_that_cannot_be_extracted_are_warned_about(tmp_path, monkeypatch, caplog):
    import logging
    q, d, s, out = _screen_inputs(tmp_path)
    calls = []

    def fake_run_module(module, module_args):
        calls.append(module)
        if module == 'align':
            open(module_args[module_args.index('-o') + 1], 'w').close()
        elif module == 'parse' and calls.count('parse') == 1:
            import os as _os
            outdir = module_args[module_args.index('-o') + 1]
            _os.makedirs(outdir, exist_ok=True)
            with open(_os.path.join(outdir, 'p1.ins_regions.tsv'), 'w') as fo:
                fo.write('contig\tstart\tend\nno_such_contig\t5\t50\n')
        return _Fake(0)

    monkeypatch.setattr(screen_mod, '_run_module', fake_run_module)
    with caplog.at_level(logging.WARNING):
        rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)])
    assert rc == 0
    assert calls == ['align', 'parse', 'parse'], 'no sensitive align without extractable regions'
    assert any('none could be extracted' in r.message for r in caplog.records)


def test_screen_accepts_a_database_path_without_the_dmnd_suffix(tmp_path, monkeypatch):
    """B9: `screen -d mydb` with mydb.dmnd on disk was 'Could not locate'; align
    resolves the implicit suffix and screen now does the same."""
    q = tmp_path / 'q.fasta'; q.write_text('>c1\nACGT\n')
    (tmp_path / 'mydb.dmnd').write_text('x')
    s = tmp_path / 'meta.tsv'; s.write_text('id\n')
    seen = {}

    class _Done(Exception):
        pass

    def _capture(module, module_args):
        seen['args'] = module_args
        raise _Done()
    monkeypatch.setattr(screen_mod, '_run_module', _capture)
    import pytest
    with pytest.raises(_Done):
        screen_mod.main(['-q', str(q), '-d', str(tmp_path / 'mydb'), '-s', str(s),
                         '-o', str(tmp_path / 'out')])
    # the resolved path (with the suffix) is what the alignment pass receives
    assert str(tmp_path / 'mydb.dmnd') in seen['args']


def test_screen_pass2_duplicates_of_fast_pass_hits_are_dropped(tmp_path):
    """B8: the padded flanks re-align the neighbouring genes; their hits must not
    be appended a second time."""
    def row(q, s, qs, qe):
        return [q, s, '99', '100', '0', '0', str(qs), str(qe), '1', '100', '1e-50', '200', '+', 'M', 'M']
    p1 = tmp_path / 'pass1.blast'
    p1.write_text('\t'.join(row('c1', 'HOSTGENE', 1000, 1300)) + '\n'
                  + '\t'.join(row('c1', 'OTHER', 9000, 9300)) + '\n')
    remapped = [row('c1', 'HOSTGENE', 1005, 1295),   # the flank gene again
                row('c1', 'DONOR', 1400, 1700)]       # the sensitive-pass find
    kept = screen_mod._drop_fast_pass_duplicates(str(p1), remapped)
    assert [r[1] for r in kept] == ['DONOR']


# ---- pipeline audit 2026-11-01, H1: the fast-pass cap scales with the tile ---

def test_fast_target_cap_defaults_to_four_per_kb_of_tile(tmp_path):
    """A flat 25 per 50 kb tile kept fewer targets than the tile has genes; on
    the example assembly the Swiss-Prot Cry toxins took every slot on contig
    019 and the whole Francisella contig was called a Bacillus contaminant."""
    assert screen_mod.resolve_fast_target_cap(_args(fast_max_target_seqs=None, fast_tile='auto')) == 200
    assert screen_mod.resolve_fast_target_cap(_args(fast_max_target_seqs=None, fast_tile='10000')) == 40
    # a small tile never drops below the old floor
    assert screen_mod.resolve_fast_target_cap(_args(fast_max_target_seqs=None, fast_tile='2000')) == 25
    # an explicit value, including 0 (no cap), wins
    assert screen_mod.resolve_fast_target_cap(_args(fast_max_target_seqs=0)) == 0
    assert screen_mod.resolve_fast_target_cap(_args(fast_max_target_seqs=25)) == 25
    # tiling off: scaled to the longest contig
    q = tmp_path / 'q.fasta'
    q.write_text('>a\n' + 'A' * 30000 + '\n>b\n' + 'C' * 120000 + '\n')
    assert screen_mod.resolve_fast_target_cap(
        _args(query=str(q), fast_max_target_seqs=None, fast_tile='off')) == 480


def test_the_real_parser_defaults_to_the_scaled_cap():
    args = screen_mod.build_parser().parse_args(['-q', 'q.fasta', '-d', 'db.dmnd', '-s', 'm', '-o', 'o'])
    cmd = screen_mod.pass1_align_args(args, 'db.dmnd', 'p1.blast')
    assert cmd[cmd.index('--max_target_seqs') + 1] == '200'


def test_fast_metadata_goes_to_the_fast_parse_and_both_reach_the_final_parse():
    a = _args(fast_metadata='u90.tsv', metadata='trembl.sql', metadata_format='uniprot_sql')
    p1 = screen_mod.pass1_parse_args(a, 'p1.blast', 'p1dir')
    assert p1[p1.index('-s') + 1] == 'u90.tsv'
    assert p1[p1.index('--metadata_format') + 1] == 'auto'
    final = screen_mod.final_parse_args(a, 'merged.blast')
    assert final[final.index('-s') + 1] == 'trembl.sql'
    assert final[final.index('--extra_metadata') + 1] == 'u90.tsv'
    # without it nothing changes
    b = _args(fast_metadata=None, metadata='m.tsv')
    assert '--extra_metadata' not in screen_mod.final_parse_args(b, 'merged.blast')
    assert screen_mod.pass1_parse_args(b, 'p1.blast', 'd')[3] == 'm.tsv'


def test_a_repeated_sourmash_db_keeps_every_database():
    """Audit 2026-11-01 H5: the dispatcher allows repeating --sourmash_db, but
    the default store action kept only the last occurrence -- GTDB dropped in
    favour of the viral database, without a word."""
    a = screen_mod.build_parser().parse_args(
        ['-q', 'q', '-d', 'd', '-s', 's', '-o', 'o',
         '--sourmash_db', 'gtdb.zip', '--sourmash_db', 'viruses.zip', 'extra.zip'])
    assert a.sourmash_db == ['gtdb.zip', 'viruses.zip', 'extra.zip']
    assert screen_mod.build_parser().parse_args(['-q', 'q', '-d', 'd', '-s', 's', '-o', 'o']).sourmash_db is None
    cmd = screen_mod.classify_args_for(a)
    assert cmd[cmd.index('--sourmash_db') + 1:cmd.index('--sourmash_db') + 4] == ['gtdb.zip', 'viruses.zip', 'extra.zip']


def test_classify_checks_every_repeated_database(tmp_path, monkeypatch, caplog):
    import logging
    from alienist import classify
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    real = tmp_path / 'v.zip'; real.write_text('x')
    with caplog.at_level(logging.ERROR, logger='alienist.classify'):
        rc = classify.main(['-i', str(tmp_path), '-b', 'x', '-q', str(tmp_path / 'q.fa'),
                            '--sourmash_db', str(tmp_path / 'missing_gtdb.zip'),
                            '--sourmash_db', str(real)])
    assert rc == 1
    assert any('missing_gtdb.zip' in r.getMessage() for r in caplog.records)


def test_screen_forwards_classify_region_shaping():
    """Audit 2026-11-01 M6: classify's 2 kb --min_region_len skipped every
    single-gene insertion region and screen had no way to lower it."""
    a = screen_mod.build_parser().parse_args(
        ['-q', 'q', '-d', 'd', '-s', 's', '-o', 'o', '--sourmash_db', 'db.zip',
         '--min_region_len', '300', '--merge_gap', '1000'])
    cmd = screen_mod.classify_args_for(a)
    assert cmd[cmd.index('--min_region_len') + 1] == '300'
    assert cmd[cmd.index('--merge_gap') + 1] == '1000'
    b = screen_mod.build_parser().parse_args(['-q', 'q', '-d', 'd', '-s', 's', '-o', 'o',
                                              '--sourmash_db', 'db.zip'])
    assert '--min_region_len' not in screen_mod.classify_args_for(b)
    assert '--min_foreign_bp' not in screen_mod.classify_args_for(b)
    c = screen_mod.build_parser().parse_args(['-q', 'q', '-d', 'd', '-s', 's', '-o', 'o',
                                              '--sourmash_db', 'db.zip', '--min_foreign_bp', '500'])
    cmd = screen_mod.classify_args_for(c)
    assert cmd[cmd.index('--min_foreign_bp') + 1] == '500'


def test_sensitive_rows_inside_the_insert_are_kept_and_flank_repeats_dropped(tmp_path):
    """Audit 2026-11-01 L2: the same-subject overlap test measured against the
    fast-pass HSP span, which includes the insertion gap, so a hit to the same
    protein INSIDE the insert was dropped; and with --fast_database the flank
    genes came back under other IDs and were not dropped at all."""
    def row(q, s, qs, qe):
        return [q, s, '99', '100', '0', '0', str(qs), str(qe), '1', '100', '1e-50', '200', '+', 'M', 'M']
    p1 = tmp_path / 'pass1.blast'
    # the host HSP spans 1000-5000 across a 2000-3500 insert; a flank gene at 5200-5800
    p1.write_text('\t'.join(row('c1', 'UniRef90_HOST', 1000, 5000)) + '\n'
                  + '\t'.join(row('c1', 'UniRef90_FLANK', 5200, 5800)) + '\n')
    remapped = [row('c1', 'UniRef90_HOST', 2100, 3400),     # same protein, inside the insert
                row('c1', 'sp|P1|FLANK_ECOLI', 5210, 5790),  # the flank gene under its UniProt ID
                row('c1', 'sp|P2|DONOR', 2000, 3500)]        # the donor
    kept = screen_mod._drop_fast_pass_duplicates(str(p1), remapped, [('c1', 2000, 3500)])
    assert [r[1] for r in kept] == ['UniRef90_HOST', 'sp|P2|DONOR']


@pytest.mark.parametrize('extra, expect_hint', [
    (['--fast_database', 'FAST'], True),
    (['--fast_database', 'FAST', '--fast_metadata', 'META'], False),
    ([], False),
])
def test_failed_fast_pass_parse_hints_at_fast_metadata(tmp_path, monkeypatch, caplog, extra, expect_hint):
    # the hint is only for a fast database parsed with the main metadata
    q, d, s, out = _screen_inputs(tmp_path)
    (tmp_path / 'fast.dmnd').write_text('x'); (tmp_path / 'fast.tsv').write_text('x')
    extra = [{'FAST': str(tmp_path / 'fast.dmnd'), 'META': str(tmp_path / 'fast.tsv')}.get(a, a) for a in extra]
    monkeypatch.setattr(screen_mod, '_run_module', lambda m, a: _Fake(1 if m == 'parse' else 0))
    with caplog.at_level('ERROR'):
        rc = screen_mod.main(['-q', str(q), '-d', str(d), '-s', str(s), '-o', str(out)] + extra)
    assert rc == 1
    assert ('needs --fast_metadata' in caplog.text) is expect_hint
