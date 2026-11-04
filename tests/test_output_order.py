"""Output files must not depend on the row order of the alignment.

DIAMOND's output order varies between runs, and contigs used to appear in the order
they were first seen in the alignment, so two runs of one input could differ in row
order. Uses the golden scenarios. No DIAMOND required.
"""

import os
import random

import pytest

from test_golden_outputs import OUTPUT_FILES, SCENARIOS, _run_parse


def _outputs(out):
    res = {}
    for fname in OUTPUT_FILES:
        path = os.path.join(out, 'g.' + fname)
        if os.path.exists(path):
            res[fname] = open(path).read()
    return res


def _alignment(work):
    paths = [f for f in os.listdir(work) if f.endswith('.blast')]
    assert len(paths) == 1, paths
    return os.path.join(work, paths[0])


@pytest.mark.parametrize('name', sorted(SCENARIOS))
@pytest.mark.parametrize('seed', [1, 2])
def test_outputs_do_not_depend_on_alignment_row_order(name, seed, tmp_path):
    work = str(tmp_path / name)
    os.makedirs(work)
    extra = SCENARIOS[name](work)
    before = _outputs(_run_parse(work, extra))

    aln = _alignment(work)
    lines = open(aln).read().splitlines(True)
    random.Random(seed).shuffle(lines)
    with open(aln, 'w') as fo:
        fo.writelines(lines)
    after = _outputs(_run_parse(work, extra))

    assert after == before


def test_contigs_are_written_in_name_order(tmp_path):
    work = str(tmp_path / 'c')
    os.makedirs(work)
    extra = SCENARIOS['identified_insertion'](work)
    aln = _alignment(work)
    # the same rows on a second contig whose name sorts first, written last
    lines = open(aln).read().splitlines(True)
    first = lines[0].split('\t')[0]
    renamed = [line.replace(first, 'a_contig', 1) for line in lines]
    with open(aln, 'w') as fo:
        fo.writelines(lines + renamed)
    out = _run_parse(work, extra)
    for fname in ('query.tsv', 'calls.tsv'):
        rows = open(os.path.join(out, 'g.' + fname)).read().splitlines()[1:]
        contigs = [row.split('\t')[0] for row in rows]
        assert contigs == sorted(contigs), fname
