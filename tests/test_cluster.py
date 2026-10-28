"""End-to-end tests for `alienist cluster` (representative DB reduction).

Gated on a real `diamond` binary. Builds a small protein set containing
near-duplicate sequences and checks that clustering collapses them to fewer
representative sequences in the output database.
"""

import os
import sys
import shutil
import subprocess

import pytest

pytestmark = [pytest.mark.diamond, pytest.mark.skipif(shutil.which('diamond') is None,
                                reason='diamond binary not available on PATH')]

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

from _synth import make_protein as _make_protein, mutate as _mutate


def _seq_count(dmnd):
    # dbinfo's "Sequences" line is printed by every DIAMOND release the suite
    # runs against; `getseq` without an output path writes to stdout on 2.1.x
    # but fails on 2.2.x ("Error opening file ."), which read as 0 sequences
    out = subprocess.run(['diamond', 'dbinfo', '--db', dmnd], capture_output=True, text=True)
    for ln in out.stdout.splitlines():
        key, _, value = ln.strip().rpartition(' ')
        if key.strip() == 'Sequences' and value.isdigit():
            return int(value)
    raise AssertionError(f'could not read the sequence count from diamond dbinfo:\n{out.stdout}\n{out.stderr}')


def test_cluster_reduces_database(tmp_path):
    work = str(tmp_path)
    # three base proteins, each with a near-identical variant -> 6 in, ~3 out
    bases = [_make_protein(s, 150) for s in (1, 2, 3)]
    records = {}
    for i, base in enumerate(bases):
        records[f'sp|P{i}a|BASE{i}'] = base
        records[f'sp|P{i}b|VAR{i}'] = _mutate(base, 5, 100 + i)

    src = os.path.join(work, 'src.faa')
    with open(src, 'w') as f:
        for k, v in records.items():
            f.write(f'>{k}\n{v}\n')

    out_db = os.path.join(work, 'rep.dmnd')
    r = subprocess.run(
        [sys.executable, '-m', 'alienist.cluster', '-i', src, '-o', out_db,
         '--approx_id', '90', '--threads', '2', '--memory_limit', '4G'],
        cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'cluster failed:\n{r.stderr}'
    assert os.path.exists(out_db)

    n_rep = _seq_count(out_db)
    assert 0 < n_rep < len(records), f'expected fewer than {len(records)} representatives, got {n_rep}'
