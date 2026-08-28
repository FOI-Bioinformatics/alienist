"""Shared test fixtures and environment isolation.

Two hazards make the suite's results depend on the developer's machine rather
than on the code, and both are neutralised here.

1. Calibration overlay. `global_functions.STAT_PARAMS` is built at import time by
   `_load_calibration()`, which overlays `$ALIENIST_CALIBRATION` (or
   `~/.config/alienist/calibration.json`) ON TOP of the packaged
   `_calibration.json` -- and the overlay wins. `alienist calibrate
   --write_calibration` creates exactly that file on a read-only install, so a
   developer who uses that feature silently changes the scoring parameters every
   later test run asserts against. Worse, benchmark and golden-file comparisons
   would then be measured at an unknown operating point.

2. parse module globals. `parse.main()` used to assign ten module-level globals
   and never restore them, so a unit test reading one without setting it picked up
   whatever the previously-run end-to-end test left behind. Those globals are gone
   (replaced by an explicit ParseContext), but the fixture stays as a tripwire: if
   one is ever reintroduced, this restores it rather than letting test order decide
   the result.
"""

import os

import pytest

from alienist import global_functions as gf
import alienist.parse as parse


# The globals parse.main() assigns (see the `global` statement in parse.main).
# Kept as a literal list so this fixture keeps working -- and keeps being
# meaningful -- as those globals are removed by the planned refactor.
_PARSE_GLOBALS = (
    'ctgs_organisms_assignments_data', 'diamond_idx_hits', 'expected_ident',
    'identity_key_to_use', 'lca_margin', 'min_donor_ident', 'taxid2organism',
    'taxids_numBP_mapped_tot', 'taxids_sID_entry', 'taxonomy_db',
)

_MISSING = object()


@pytest.fixture(scope='session', autouse=True)
def _isolate_calibration_overlay(tmp_path_factory):
    """Ensure the tests score with the packaged calibration, not a user overlay.

    Points ALIENIST_CALIBRATION at a path that does not exist and rebuilds
    STAT_PARAMS in place. If an overlay was in effect and actually changed a
    value, say so explicitly -- that is the diagnostic whose absence would
    otherwise turn this into a confusing assertion failure in an unrelated test.
    """
    overlay = gf._calibration_overlay_path()
    had_overlay = os.path.exists(overlay)
    before = dict(gf.STAT_PARAMS)

    os.environ['ALIENIST_CALIBRATION'] = str(
        tmp_path_factory.mktemp('no_calibration') / 'absent.json')
    packaged = gf._load_calibration()
    gf.STAT_PARAMS.clear()
    gf.STAT_PARAMS.update(packaged)

    if had_overlay:
        changed = {k: (before[k], packaged[k]) for k in packaged if before.get(k) != packaged[k]}
        if changed:
            print(f'\n[tests] ignoring calibration overlay {overlay}; it changed {changed}')
    yield
    gf.STAT_PARAMS.clear()
    gf.STAT_PARAMS.update(before)
    os.environ.pop('ALIENIST_CALIBRATION', None)


@pytest.fixture(autouse=True)
def _restore_parse_globals():
    """Snapshot and restore parse's module globals around every test."""
    saved = {name: getattr(parse, name, _MISSING) for name in _PARSE_GLOBALS}
    yield
    for name, value in saved.items():
        if value is _MISSING:
            if hasattr(parse, name):
                delattr(parse, name)
        else:
            setattr(parse, name, value)


# ---- gate visibility -------------------------------------------------------
#
# Parts of this suite only run when an external dependency or an opt-in variable
# is present: DIAMOND, sourmash, plotly, a Swiss-Prot database, a fork-capable
# platform. `-ra` lists each skip individually, which on a full run scrolls past
# and reads as noise. What a developer actually needs to know is one line: which
# capabilities were exercised at all. A green run with sourmash absent is a
# weaker result than a green run with it present, and nothing said so.

def _probe(kind, name):
    if kind == 'import':
        import importlib.util
        return importlib.util.find_spec(name) is not None
    if kind == 'binary':
        import shutil
        return shutil.which(name) is not None
    if kind == 'fork':
        # parse only forks where fork is the default start method; macOS is
        # short-circuited to sequential, so 'posix exists' is the wrong question
        import multiprocessing
        return multiprocessing.get_start_method(allow_none=False) == 'fork'
    return bool(os.environ.get(name))


#: (marker, label, probe) -- the probe is what makes the roll-up honest. Several
#: gates use pytest.importorskip rather than a marker, so counting marked tests
#: alone would report nothing at all for them, which is the blind spot this hook
#: exists to close.
_GATES = (
    ('diamond', 'DIAMOND binary', ('binary', 'diamond')),
    ('sourmash', 'sourmash CLI', ('binary', 'sourmash')),
    ('plotly', 'plotly (report extra)', ('import', 'plotly')),
    ('realdata', 'real Swiss-Prot run (ALIENIST_REALDATA)', ('env', 'ALIENIST_REALDATA')),
    ('linux_only', 'fork-based multiprocessing', ('fork', '')),
)


def pytest_terminal_summary(terminalreporter):
    """One line per optional gate: was the capability present, and what ran."""
    counts = {}
    for outcome in ('passed', 'skipped'):
        for report in terminalreporter.stats.get(outcome, []):
            for marker, _label, _probe_spec in _GATES:
                if marker in report.keywords:
                    counts.setdefault(marker, {'passed': 0, 'skipped': 0})[outcome] += 1

    terminalreporter.write_sep('-', 'optional test gates')
    for marker, label, probe_spec in _GATES:
        present = _probe(*probe_spec)
        seen = counts.get(marker, {'passed': 0, 'skipped': 0})
        state = 'present' if present else 'ABSENT'
        detail = ''
        if seen['passed'] or seen['skipped']:
            detail = f" -- {seen['passed']} ran, {seen['skipped']} skipped"
        terminalreporter.write_line(f'  {label}: {state}{detail}')
    if not all(_probe(*spec) for _m, _l, spec in _GATES):
        terminalreporter.write_line(
            '  (a green run with a gate ABSENT covers less than one without)')
