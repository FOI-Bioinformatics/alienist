#!/usr/bin/env python3
"""Calibrate the insertion-confidence thresholds against a labelled benchmark.

Alienist's confidence score is a heuristic evidence index; the high/medium cut-offs
that turn it into a call were previously asserted constants. This module tunes them
to data: it pairs Alienist parse outputs (`*.ins.tsv`) with a per-case ground-truth
file (`truth.json`), scores each reported insertion as a true or false foreign
call by coordinate overlap, and reports precision/recall with an ROC/PR sweep over
the threshold. With `--write_calibration` it writes the chosen cut-offs to
`alienist/_calibration.json`, which `global_functions.STAT_PARAMS` loads at import.

Benchmark layout (one sub-directory per case under --benchmark_dir):
    case_x/
        <basename>.ins.tsv      # a Alienist parse output
        truth.json              # ground-truth foreign loci (see read_truth)

truth.json schema (lenient): either a list of loci, or an object with an
"insertions"/"foreign" list. Each locus needs a contig name and start/end:
    {"insertions": [{"contig": "ctg1", "start": 1000, "end": 1500, "foreign": true}]}
Loci with "foreign": false (or absent) are treated as negatives (must NOT be called).

The pure functions (match_insertion, labelled_scores, precision_recall_at,
roc_points, pr_points, choose_thresholds) take plain data so they can be unit
tested without any files or DIAMOND.
"""

import argparse
import json
import os
import sys


# ---- TSV / truth loading ---------------------------------------------------

def read_tsv(path):
    """Read a tab-separated file with a header row into a list of dicts."""
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            if not line.strip():
                continue
            rows.append(dict(zip(header, line.rstrip('\n').split('\t'))))
    return rows


def read_truth(path):
    """Load ground-truth foreign loci as {contig: [(start, end, is_foreign), ...]}."""
    with open(path) as fh:
        data = json.load(fh)
    if isinstance(data, dict):
        loci = data.get('insertions') or data.get('foreign') or data.get('loci') or []
    else:
        loci = data
    truth = {}
    for locus in loci:
        contig = str(locus.get('contig', locus.get('ins_loci_name', '')))
        start = int(locus['start'])
        end = int(locus['end'])
        is_foreign = bool(locus.get('foreign', True))
        truth.setdefault(contig, []).append((min(start, end), max(start, end), is_foreign))
    return truth


def _parse_coords(text):
    """Parse 'start-end' (or 'start') into (start, end); None on failure."""
    try:
        parts = str(text).split('-')
        start = int(parts[0])
        end = int(parts[-1])
        return min(start, end), max(start, end)
    except (ValueError, IndexError):
        return None


# ---- matching + scoring ----------------------------------------------------

def match_insertion(contig, coords, truth, min_overlap=1):
    """Return True/False/None for an insertion against the truth loci of its contig.

    True  -> overlaps a locus labelled foreign (a correct foreign call),
    False -> overlaps only non-foreign loci, or the contig has loci but none match,
    None  -> the contig is absent from the truth (unlabelled; excluded from scoring).
    """
    if contig not in truth or coords is None:
        return None
    span = None
    for start, end, is_foreign in truth[contig]:
        overlap = min(coords[1], end) - max(coords[0], start) + 1
        if overlap >= min_overlap:
            if is_foreign:
                return True
            span = False
    return span if span is not None else False


def labelled_scores(ins_rows, truth):
    """Pair each insertion's confidence with its ground-truth label.
    Returns a list of (confidence, is_true_foreign) for rows that could be labelled."""
    scored = []
    for row in ins_rows:
        contig = row.get('ins_loci_name', '')
        coords = _parse_coords(row.get('ins_loci_coordinates', ''))
        label = match_insertion(contig, coords, truth)
        if label is None:
            continue
        try:
            conf = float(row.get('confidence', ''))
        except ValueError:
            continue
        scored.append((conf, label))
    return scored


def precision_recall_at(threshold, scored):
    """Precision, recall, F1 and counts when calling foreign at confidence>=threshold."""
    tp = sum(1 for s, y in scored if s >= threshold and y)
    fp = sum(1 for s, y in scored if s >= threshold and not y)
    fn = sum(1 for s, y in scored if s < threshold and y)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    return {'threshold': round(threshold, 3), 'precision': round(precision, 4),
            'recall': round(recall, 4), 'f1': round(f1, 4), 'tp': tp, 'fp': fp, 'fn': fn}


def _auc(points):
    """Trapezoidal area under a curve given (x, y) points sorted by x."""
    pts = sorted(points)
    area = 0.0
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        area += (x1 - x0) * (y0 + y1) / 2.0
    return round(area, 4)


def roc_points(scored):
    """ROC (false-positive-rate, true-positive-rate) points plus AUC."""
    pos = sum(1 for _, y in scored if y)
    neg = len(scored) - pos
    pts = [(0.0, 0.0), (1.0, 1.0)]
    for thr, _ in scored:
        tp = sum(1 for s, y in scored if s >= thr and y)
        fp = sum(1 for s, y in scored if s >= thr and not y)
        tpr = tp / pos if pos else 0.0
        fpr = fp / neg if neg else 0.0
        pts.append((round(fpr, 4), round(tpr, 4)))
    pts = sorted(set(pts))
    return {'points': pts, 'auc': _auc(pts)}


def pr_points(scored):
    """Precision-recall points plus average precision (area under the PR curve)."""
    pts = []
    for thr in sorted(set(s for s, _ in scored)):
        m = precision_recall_at(thr, scored)
        pts.append((m['recall'], m['precision']))
    pts = sorted(set(pts))
    return {'points': pts, 'auprc': _auc(pts)}


def choose_thresholds(scored, medium_recall_target=0.95, grid_step=0.01):
    """Pick the 'high' cut-off (max F1) and 'medium' cut-off (lowest threshold still
    reaching the recall target). Falls back to the documented defaults when there is
    no signal. Returns {'confidence_high', 'confidence_medium'} ordered medium<high."""
    from . import global_functions as gf
    if not any(y for _, y in scored):
        return {'confidence_high': gf._STAT_DEFAULTS['confidence_high'],
                'confidence_medium': gf._STAT_DEFAULTS['confidence_medium']}
    grid = [i * grid_step for i in range(int(1 / grid_step) + 1)]
    best_high = max(grid, key=lambda t: precision_recall_at(t, scored)['f1'])
    medium_candidates = [t for t in grid if precision_recall_at(t, scored)['recall'] >= medium_recall_target]
    best_medium = max(medium_candidates) if medium_candidates else min(grid)
    if best_medium >= best_high:
        best_medium = max(0.0, best_high - 0.2)
    return {'confidence_high': round(best_high, 3),
            'confidence_medium': round(best_medium, 3)}


# ---- benchmark walking + report --------------------------------------------

def discover_cases(benchmark_dir, truth_name='truth.json'):
    """Find (ins_tsv, truth_json) pairs: one per sub-directory containing both."""
    cases = []
    for root, _dirs, files in os.walk(benchmark_dir):
        if truth_name not in files:
            continue
        ins_files = [f for f in files if f.endswith('.ins.tsv')]
        if not ins_files:
            continue
        cases.append((os.path.join(root, sorted(ins_files)[0]),
                      os.path.join(root, truth_name)))
    return sorted(cases)


def evaluate(cases):
    """Collect labelled scores across all cases and compute the summary metrics."""
    scored = []
    per_case = []
    for ins_tsv, truth_json in cases:
        rows = read_tsv(ins_tsv)
        truth = read_truth(truth_json)
        case_scored = labelled_scores(rows, truth)
        scored.extend(case_scored)
        per_case.append({'case': os.path.dirname(ins_tsv), 'n_labelled': len(case_scored),
                         'n_foreign': sum(1 for _, y in case_scored if y)})
    chosen = choose_thresholds(scored) if scored else None
    return {
        'n_cases': len(cases),
        'n_labelled_insertions': len(scored),
        'n_true_foreign': sum(1 for _, y in scored if y),
        'per_case': per_case,
        'roc': roc_points(scored) if scored else None,
        'pr': pr_points(scored) if scored else None,
        'at_chosen_high': precision_recall_at(chosen['confidence_high'], scored) if chosen else None,
        'chosen_thresholds': chosen,
    }


def render_markdown(result):
    """Human-readable calibration report."""
    lines = ['# Alienist confidence calibration', '']
    lines.append(f"- Cases: {result['n_cases']}")
    lines.append(f"- Labelled insertions: {result['n_labelled_insertions']} "
                 f"({result['n_true_foreign']} true foreign)")
    if result['roc']:
        lines.append(f"- ROC AUC: {result['roc']['auc']}")
        lines.append(f"- PR AUPRC: {result['pr']['auprc']}")
    chosen = result['chosen_thresholds']
    if chosen:
        lines.append('')
        lines.append('## Chosen thresholds')
        lines.append(f"- confidence_high (max F1): {chosen['confidence_high']}")
        lines.append(f"- confidence_medium (recall target): {chosen['confidence_medium']}")
        m = result['at_chosen_high']
        lines.append(f"- at high cut-off: precision {m['precision']}, recall {m['recall']}, "
                     f"F1 {m['f1']} (tp {m['tp']}, fp {m['fp']}, fn {m['fn']})")
    if not result['n_labelled_insertions']:
        lines.append('')
        lines.append('No labelled insertions found -- check that each case has a '
                     '*.ins.tsv and a truth.json with matching contig names.')
    return '\n'.join(lines) + '\n'


def write_calibration(chosen, path=None):
    """Merge chosen thresholds into alienist/_calibration.json (preserving other keys)."""
    if path is None:
        path = os.path.join(os.path.dirname(__file__), '_calibration.json')
    existing = {}
    if os.path.exists(path):
        try:
            with open(path) as fh:
                existing = json.load(fh)
        except ValueError:
            existing = {}
    existing.update(chosen)
    with open(path, 'w') as fh:
        json.dump(existing, fh, indent=2, sort_keys=True)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description='Calibrate insertion-confidence thresholds against a labelled benchmark.')
    ap.add_argument('--benchmark_dir', required=True, help='Directory of benchmark cases (each a sub-dir with a *.ins.tsv and a truth.json)')
    ap.add_argument('--truth_name', default='truth.json', help='Ground-truth filename within each case directory (default: truth.json)')
    ap.add_argument('--output', default=None, help='Write the markdown report here (default: <benchmark_dir>/calibration_report.md)')
    ap.add_argument('--json_output', default=None, help='Also write the full metrics as JSON here')
    ap.add_argument('--write_calibration', action='store_true', help='Write the chosen thresholds to alienist/_calibration.json so parse uses them')
    args = ap.parse_args(argv)

    cases = discover_cases(args.benchmark_dir, args.truth_name)
    if not cases:
        print(f'No benchmark cases (*.ins.tsv + {args.truth_name}) found under {args.benchmark_dir}', file=sys.stderr)
    result = evaluate(cases)

    report = render_markdown(result)
    out = args.output or os.path.join(args.benchmark_dir, 'calibration_report.md')
    with open(out, 'w') as fh:
        fh.write(report)
    print(report)
    print(f'-> wrote {out}')
    if args.json_output:
        with open(args.json_output, 'w') as fh:
            json.dump(result, fh, indent=2)
        print(f'-> wrote {args.json_output}')
    if args.write_calibration and result['chosen_thresholds']:
        path = write_calibration(result['chosen_thresholds'])
        print(f'-> wrote calibrated thresholds to {path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
