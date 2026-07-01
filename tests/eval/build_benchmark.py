#!/usr/bin/env python3
"""Assemble the Alienist evaluation benchmark from the (un-committed) test data.

Collects Alienist parse outputs that already exist in the test-data `demo_runs/`
directory and pairs each with a `truth.json` in the schema `alienist.evaluate`
consumes (it normalises the GFP `insert_at` form and the genomic-island form on
the fly). The result is a `benchmark/` tree of per-case directories that
`alienist evaluate --benchmark_dir <benchmark>` scores.

This script does NOT run DIAMOND -- it reuses the cached parse outputs. Cases that
need a fresh alignment (the full spike-in suite) are documented in the performance
report as a reproducible recipe rather than built here, to keep the benchmark fast
and deterministic.

Usage:
    python tests/eval/build_benchmark.py \
        --testdata ~/Desktop/alienist_testdata \
        --out ~/Desktop/alienist_testdata/benchmark
"""

import argparse
import os
import shutil


# case name -> (parse-output subdir under demo_runs, basename, truth json under demo_runs)
CASES = {
    'gfp':    ('ecoli_gfp_mob', 'ecoli_gfp', 'ecoli_gfp.truth.json'),
    'sakai':  ('sakai_mob',     'sakai',     'sakai_region_truth.json'),
    'mg1655': ('mg1655_mob',    'mg1655',    None),  # prophage; truth optional (NCBI GFF notes)
}
_OUT_EXT = ('.ins.tsv', '.query.tsv', '.composition.tsv', '.query_conflicts.tsv', '.run_info.json')


def build(testdata, out):
    demo = os.path.join(testdata, 'demo_runs')
    os.makedirs(out, exist_ok=True)
    built = []
    for case, (subdir, basename, truth_name) in CASES.items():
        src = os.path.join(demo, subdir)
        ins = os.path.join(src, basename + '.ins.tsv')
        if not os.path.exists(ins):
            print(f'skip {case}: no parse output at {ins}')
            continue
        dst = os.path.join(out, case)
        os.makedirs(dst, exist_ok=True)
        for ext in _OUT_EXT:
            f = os.path.join(src, basename + ext)
            if os.path.exists(f):
                shutil.copy(f, dst)
        if truth_name:
            tsrc = os.path.join(demo, truth_name)
            if os.path.exists(tsrc):
                shutil.copy(tsrc, os.path.join(dst, 'truth.json'))
        built.append(case)
        print(f'built case {case} -> {dst}')
    return built


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--testdata', default=os.path.expanduser('~/Desktop/alienist_testdata'))
    ap.add_argument('--out', default=None)
    args = ap.parse_args(argv)
    out = args.out or os.path.join(args.testdata, 'benchmark')
    built = build(args.testdata, out)
    print(f'\n{len(built)} case(s) built under {out}: {", ".join(built)}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
