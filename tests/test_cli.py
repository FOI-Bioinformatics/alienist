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

def test_parse_missing_input_returns_nonzero(tmp_path):
    r = _run(['alienist.parse', '-i', '/no/such/file', '-s', '/no/such/db',
              '-o', str(tmp_path / 'out')])
    assert r.returncode != 0


def test_align_missing_query_returns_nonzero(tmp_path):
    r = _run(['alienist.align', '-q', '/no/such/query', '-d', '/no/such/db',
              '-o', str(tmp_path / 'aln')])
    assert r.returncode != 0


def test_align_default_max_target_seqs_is_exhaustive():
    # whole-genome align must not cap hits per contig by default (regression guard:
    # the previous default of 25 starved the calibration benchmark of true donors,
    # see docs/2026-08-17-recalibration.md). Assert the REAL default, not the help
    # text -- the default could revert with the wording left untouched.
    from alienist import align as align_mod
    args = align_mod.build_parser().parse_args(['-q', 'q.fa', '-d', 'db.dmnd', '-o', 'out'])
    assert args.max_target_seqs == 0, 'align must default to an exhaustive search'
    out = (_run(['alienist.align', '--help']).stdout).lower()
    assert 'exhaustive' in out and 'per query' in out


def test_build_missing_input_returns_nonzero(tmp_path):
    r = _run(['alienist.build', '-i', '/no/such/fasta', '-o', str(tmp_path / 'db.dmnd')])
    assert r.returncode != 0


def test_dispatcher_propagates_submodule_failure(tmp_path):
    # dispatching to a submodule that fails must surface a non-zero code
    r = _run(['alienist.alienist', 'parse', '-i', '/no/such/file',
              '-s', '/no/such/db', '-o', str(tmp_path / 'out')])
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


# ---- documentation drift (audit 2026-10-12, step 10) ------------------------

# Option spellings that are deliberate aliases of a documented option; the
# documentation names them as aliases rather than listing them per command.
_ALIASES = {'--db', '--swissprot', '--help', '--version'}

_SUBCOMMANDS = ('download', 'build', 'metadata', 'uniref_metadata', 'cluster', 'align',
                'parse', 'report', 'screen', 'calibrate', 'evaluate', 'classify')


def _declared_options(subcommand):
    """Long option names declared by `alienist <subcommand>`, read from the
    option lines of its --help (not from help text, which mentions DIAMOND's
    own flags such as --id)."""
    import re
    r = subprocess.run([sys.executable, '-m', f'alienist.{subcommand}', '--help'],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    found = set()
    for line in r.stdout.splitlines():
        if re.match(r'^\s{2,}-', line):            # an argparse option line
            head = line.split('  ')[0] if not line.startswith('  -') else line.strip().split('  ')[0]
            found.update(re.findall(r'(--[a-zA-Z_]+)', head))
    return found


def test_every_cli_flag_is_documented():
    # 34 options had accumulated with no mention in README.md or docs/usage.md
    import os, re
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    docs = open(os.path.join(root, 'README.md')).read() + open(os.path.join(root, 'docs', 'usage.md')).read()
    mentioned = set(re.findall(r'(?<![\w-])(--[a-zA-Z_]+)(?![\w-])', docs))
    undocumented = {}
    for sub in _SUBCOMMANDS:
        missing = sorted(f for f in _declared_options(sub) - _ALIASES if f not in mentioned)
        if missing:
            undocumented[sub] = missing
    assert not undocumented, f'options missing from README.md/docs/usage.md: {undocumented}'
