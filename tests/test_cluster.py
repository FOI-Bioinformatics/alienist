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
    out = subprocess.run(['diamond', 'getseq', '-d', dmnd], capture_output=True, text=True)
    return sum(1 for ln in out.stdout.splitlines() if ln.startswith('>'))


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
