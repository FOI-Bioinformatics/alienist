"""CLI integration tests for the dispatcher and submodule entry points.

These exercise argument handling and, importantly, that failures propagate as
non-zero exit codes (a regression guard for the silent-failure bug where
submodules exited 0 on error). They do not require DIAMOND.
"""

import subprocess
import sys


def _run(args):
    return subprocess.run([sys.executable, '-m'] + args,
                          capture_output=True, text=True)


# ---- dispatcher -----------------------------------------------------------

def test_dispatcher_no_args_prints_help_and_succeeds():
    r = _run(['alienist.alienist'])
    assert r.returncode == 0
    assert 'submodule' in (r.stdout + r.stderr).lower()


def test_dispatcher_invalid_submodule_fails():
    r = _run(['alienist.alienist', 'not_a_submodule'])
    assert r.returncode != 0


def test_dispatcher_rejects_duplicate_arguments():
    r = _run(['alienist.alienist', 'parse', '-i', 'a', '-i', 'b'])
    assert r.returncode != 0
    assert 'multiple' in (r.stdout + r.stderr).lower()


# ---- submodule exit codes -------------------------------------------------

def test_parse_missing_input_returns_nonzero():
    r = _run(['alienist.parse', '-i', '/no/such/file', '-s', '/no/such/db',
              '-o', '/tmp/alienist_test_out'])
    assert r.returncode != 0


def test_align_missing_query_returns_nonzero():
    r = _run(['alienist.align', '-q', '/no/such/query', '-d', '/no/such/db',
              '-o', '/tmp/alienist_test_aln'])
    assert r.returncode != 0


def test_align_default_max_target_seqs_is_exhaustive():
    # whole-genome align must not cap hits per contig by default (regression guard:
    # the previous default of 25 dropped real hits on multi-gene contigs)
    r = _run(['alienist.align', '--help'])
    out = (r.stdout + r.stderr).lower()
    assert 'exhaustive' in out
    assert 'per query' in out


def test_build_missing_input_returns_nonzero():
    r = _run(['alienist.build', '-i', '/no/such/fasta', '-o', '/tmp/alienist_test.dmnd'])
    assert r.returncode != 0


def test_dispatcher_propagates_submodule_failure():
    # dispatching to a submodule that fails must surface a non-zero code
    r = _run(['alienist.alienist', 'parse', '-i', '/no/such/file',
              '-s', '/no/such/db', '-o', '/tmp/alienist_test_out'])
    assert r.returncode != 0


# ---- align: missing DIAMOND binary is a clean error -----------------------

def test_align_missing_diamond_binary_returns_nonzero(tmp_path):
    import os
    q = tmp_path / 'q.fasta'; q.write_text('>c\nACGTACGTACGT\n')
    d = tmp_path / 'db.dmnd'; d.write_text('x')
    out = tmp_path / 'aln.blast'
    env = dict(os.environ, PATH='')   # hide the diamond binary
    r = subprocess.run([sys.executable, '-m', 'alienist.align',
                        '-q', str(q), '-d', str(d), '-o', str(out)],
                       capture_output=True, text=True, env=env)
    assert r.returncode == 1
    assert 'DIAMOND not found' in (r.stdout + r.stderr)


# ---- screen: composition scan runs by default in the thorough workflow ------

def test_screen_final_parse_runs_composition_by_default():
    from alienist import screen
    # parse runs composition by default, so no extra flag when enabled and no sourmash
    assert screen.final_parse_extra_flags(None, True) == []
    # opt-out passes --no_composition_scan through to parse
    assert screen.final_parse_extra_flags(None, False) == ['--no_composition_scan']
    # with sourmash: the nucleotide-layer ROIs are emitted (composition still default-on)
    assert screen.final_parse_extra_flags(['gtdb.zip'], True) == ['--emit_ins_regions']
