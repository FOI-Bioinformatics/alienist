#!/usr/bin/env python3
"""Calibrate the insertion and foreign-region calls against a labelled benchmark.

Alienist's confidence scores are heuristic evidence indices. For insertions, this
module tunes the high/medium cut-offs that turn the score into a call to data: it pairs Alienist parse outputs (`*.ins.tsv`) with a per-case ground-truth
file (`truth.json`), scores each reported insertion as a true or false foreign
call by coordinate overlap, and reports precision/recall with an ROC/PR sweep over
the threshold. For cases with a `*.foreign_regions.tsv` it does the same for the
region calls and also searches the region score's weights (optimise_region_params).
With `--write_calibration` it writes the chosen parameters to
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

from . import global_functions as _gf
from . import provenance as provenance_module


# ---- TSV / truth loading ---------------------------------------------------

# Shared TSV reader (re-exported so `evaluate` and callers keep importing it here).
read_tsv = _gf.read_tsv          # re-exported for the report module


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


# Shared coordinate parser (re-exported under the historical private name so
# `evaluate` and other callers keep importing it here).
_parse_coords = _gf.parse_coords  # module-local alias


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
    """ROC (false-positive-rate, true-positive-rate) points plus AUC.

    The AUC is None when the labelled set holds a single class: with no negatives
    (or no positives) there is no ranking to measure, and reporting 1.0 (or 0.0)
    for it read as a perfect (or inverted) classifier."""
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
    return {'points': pts, 'auc': _auc(pts) if pos and neg else None}


def pr_points(scored):
    """Precision-recall points, in threshold order (descending threshold, so
    recall is non-decreasing along the list), plus the average precision.

    `auprc` is the step-wise average precision, sum over thresholds of
    (recall gain) x precision -- the standard, interpolation-free area under the
    PR curve. The previous version sorted the (recall, precision) pairs
    lexicographically and ran the trapezoid rule over them; the PR curve is not
    monotone in recall, so at a repeated recall the segment was always taken
    from the lowest precision, and the area below the smallest observed recall
    was dropped (0.375 for a set whose average precision is 0.833). None when
    there is no positive to recall."""
    pos = sum(1 for _, y in scored if y)
    pts = [(0.0, 1.0)]
    ap = 0.0
    prev_recall = 0.0
    for thr in sorted(set(s for s, _ in scored), reverse=True):
        tp = sum(1 for s, y in scored if s >= thr and y)
        fp = sum(1 for s, y in scored if s >= thr and not y)
        precision = tp / (tp + fp) if (tp + fp) else 0.0
        recall = tp / pos if pos else 0.0
        pts.append((round(recall, 4), round(precision, 4)))
        # from the unrounded values: rounding the precision first put the area
        # off in the fourth decimal
        ap += (recall - prev_recall) * precision
        prev_recall = recall
    return {'points': pts, 'auprc': round(ap, 4) if pos else None}


def choose_thresholds(scored, medium_recall_target=0.95, grid_step=0.01):
    """Pick the 'high' and 'medium' cut-offs from labelled scores. Falls back to
    the documented defaults when there is no signal. Returns
    {'confidence_high', 'confidence_medium'} ordered medium < high.

    high: the middle of the plateau of thresholds that reach the maximum F1.
    `max(grid, key=f1)` returned the plateau's LOWEST threshold, i.e. one grid
    step above the highest-scoring negative, the least possible margin; the
    middle of the plateau is the maximum-margin cut between the negatives below
    it and the positives above.

    medium: the highest threshold that still reaches the recall target, when
    that lies below high. When high itself already reaches the target (the usual
    case for well-separated data) the medium cut is placed in the gap between the
    highest-scoring negative below high and high, so "medium" means "above every
    known negative but short of the max-F1 margin". It was `high - 0.2`, a
    constant that landed below every negative in a separable set."""
    from . import global_functions as gf
    if not any(y for _, y in scored):
        return {'confidence_high': gf._STAT_DEFAULTS['confidence_high'],
                'confidence_medium': gf._STAT_DEFAULTS['confidence_medium']}
    # round: 35*0.01 is 0.35000000000000003, which would fail a >= against an
    # exact 0.35 score
    grid = [round(i * grid_step, 10) for i in range(int(1 / grid_step) + 1)]
    f1_at = {t: precision_recall_at(t, scored)['f1'] for t in grid}
    best_f1 = max(f1_at.values())
    plateau = [t for t in grid if f1_at[t] == best_f1]
    best_high = plateau[len(plateau) // 2]
    if precision_recall_at(best_high, scored)['recall'] < medium_recall_target:
        # the high cut misses too many positives: medium is the highest threshold
        # that still reaches the recall target (below high by construction)
        medium_candidates = [t for t in grid
                             if precision_recall_at(t, scored)['recall'] >= medium_recall_target]
        best_medium = max(medium_candidates) if medium_candidates else min(grid)
    else:
        negatives_below = [s for s, y in scored if not y and s < best_high]
        if negatives_below:
            best_medium = (max(negatives_below) + best_high) / 2.0
        else:
            best_medium = max(0.0, best_high - 0.2)
    return {'confidence_high': round(best_high, 3),
            'confidence_medium': round(best_medium, 3)}


# ---- region calibration (weights + thresholds) -----------------------------

# Grids for the coordinate-ascent weight search (see optimise_region_params).
_REGION_WEIGHT_GRIDS = {
    'region_weight_taxonomy':   [0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
    'region_weight_composition':[0.2, 0.3, 0.4, 0.5, 0.6],
    'region_mobility_bonus':    [0.05, 0.10, 0.15, 0.20, 0.25],
    'region_nucleotide_bonus':  [0.10, 0.15, 0.20, 0.25, 0.30],
    'region_tsd_bonus':         [0.05, 0.10, 0.15],
}


def region_signals_from_row(row):
    """Extract regions.score_region's signal arguments from a .foreign_regions.tsv row,
    plus whether the region is composition-only (no taxonomic / protein corroboration).
    Delegates to regions.signals_from_row so calibration reads exactly the columns
    parse writes (including tsd and nucleotide_relation)."""
    from . import regions
    return regions.signals_from_row(row)


def labelled_region_signals(region_rows, truth, min_overlap=1):
    """Pair each foreign region with its ground-truth label AND its raw signals, so any
    candidate weight vector can be re-scored later. Returns a list of dicts
    {signals, composition_only, label} for regions that could be labelled (contig in
    truth). label is True if the region overlaps a foreign truth locus, else False."""
    out = []
    for row in region_rows:
        contig = row.get('contig', '')
        coords = _parse_coords(f"{row.get('start', '')}-{row.get('end', '')}")
        label = match_insertion(contig, coords, truth, min_overlap)
        if label is None:
            continue
        sig = region_signals_from_row(row)
        out.append({'signals': sig, 'composition_only': sig.pop('composition_only'),
                    'label': bool(label)})
    return out


def _score_labelled(labelled, params):
    """Re-score every labelled region with regions.score_region under `params`.
    Returns [(score, label), ...]."""
    from . import regions
    scored = []
    for item in labelled:
        s = item['signals']
        score, _call, _n, _ev = regions.score_region(
            s['tax_distance'], s['host_confidence'], s['gc_z'], s['tetra_z'],
            s['mobility'], s['nucleotide_relation'], tsd=s.get('tsd', False),
            params=params)
        scored.append((score, item['label']))
    return scored


def _best_f1(scored, grid_step=0.01):
    """Best achievable F1 over the score grid (for the weight search objective)."""
    if not scored:
        return 0.0
    # round: 35*0.01 is 0.35000000000000003, which would fail a >= against an
    # exact 0.35 score
    grid = [round(i * grid_step, 10) for i in range(int(1 / grid_step) + 1)]
    return max(precision_recall_at(t, scored)['f1'] for t in grid)


# Minimum labelled regions (with both classes present) before we trust a fit enough
# to move a parameter off its documented default.
_MIN_LABELLED = 12

_REGION_KEYS = ('region_weight_taxonomy', 'region_weight_composition',
                'region_mobility_bonus', 'region_nucleotide_bonus', 'region_tsd_bonus',
                'region_high', 'region_medium', 'region_composition_only_cap')


def _fit_composition_cap(labelled, params, region_medium_ref, region_high_ref,
                         comp_precision_target=0.5):
    """Choose region_composition_only_cap from the composition-only regions, using their
    UNCAPPED scores so the decision is not circular. When composition-only regions reach
    the precision target they may be 'medium' candidates (cap between medium and high);
    otherwise they are demoted to 'low' (cap just below medium) — a compositional anomaly
    with no taxonomic/mobility corroboration is a weak, low-precision call."""
    uncapped = dict(params); uncapped['region_composition_only_cap'] = 1.0
    comp = [(it, _score_labelled([it], uncapped)[0][0])
            for it in labelled if it['composition_only']]
    if not comp:
        return round((region_medium_ref + region_high_ref) / 2.0, 3)
    called = [it['label'] for it, s in comp if s >= region_medium_ref]
    precision = sum(called) / len(called) if called else 0.0
    if precision >= comp_precision_target:
        return round((region_medium_ref + region_high_ref) / 2.0, 3)   # allow medium
    return round(max(0.0, region_medium_ref - 0.05), 3)                # demote to low


def optimise_region_params(labelled, base=None, passes=2):
    """Joint weight + threshold calibration for the foreign-region caller.

    Because .foreign_regions.tsv carries every input signal, any candidate weight vector
    is re-scored with regions.score_region. Steps: (1) coordinate-ascent over the four
    region weights maximising best-achievable F1; (2) fit the composition-only cap on the
    composition-only subset (relative to the DEFAULT medium/high, so a large noisy
    composition-only population cannot itself distort the thresholds); (3) with the cap
    applied, pick region_high (max F1) / region_medium (recall target) via
    choose_thresholds. Falls back to the documented defaults when the labelled set is too
    small or single-class to trust. Returns (params_dict, metrics)."""
    from . import global_functions as gf
    n_true = sum(1 for it in labelled if it['label'])
    n_false = len(labelled) - n_true
    defaults = {k: gf._STAT_DEFAULTS[k] for k in _REGION_KEYS}
    if len(labelled) < _MIN_LABELLED or n_true < 2 or n_false < 2:
        return defaults, {'n_labelled': len(labelled), 'n_true': n_true,
                          'insufficient': True, 'at_high': None, 'roc_auc': None}

    params = dict(base if base is not None else gf.STAT_PARAMS)
    params['region_composition_only_cap'] = 1.0    # uncapped during the weight search
    for _ in range(passes):
        for key, grid in _REGION_WEIGHT_GRIDS.items():
            best_v, best_f1 = params[key], _best_f1(_score_labelled(labelled, params))
            for v in grid:
                cand = dict(params); cand[key] = v
                f1 = _best_f1(_score_labelled(labelled, cand))
                if f1 > best_f1:
                    best_f1, best_v = f1, v
            params[key] = best_v

    # The call thresholds are kept at their documented defaults: against an incomplete
    # genomic-island reference (high-precision / low-recall), a max-F1 search over
    # region_high/region_medium is not robustly identified -- once the composition-only
    # cap removes the noise, almost any threshold separates the remainder, so the search
    # swings to extremes. The composition-only cap is the decision-relevant, robust lever;
    # region_high/region_medium stay at defaults unless a future, completeness-controlled
    # benchmark constrains them.
    params['region_high'] = gf._STAT_DEFAULTS['region_high']
    params['region_medium'] = gf._STAT_DEFAULTS['region_medium']
    params['region_composition_only_cap'] = _fit_composition_cap(
        labelled, params, params['region_medium'], params['region_high'])

    scored = _score_labelled(labelled, params)
    chosen = {k: params[k] for k in _REGION_KEYS}
    metrics = {'n_labelled': len(labelled), 'n_true': n_true, 'insufficient': False,
               'at_high': precision_recall_at(params['region_high'], scored),
               'roc_auc': roc_points(scored)['auc'],
               'at_default': precision_recall_at(params['region_high'],
                   _score_labelled(labelled, {**params, 'region_composition_only_cap': gf._STAT_DEFAULTS['region_composition_only_cap']}))}
    return chosen, metrics


def evaluate_regions(region_cases):
    """Collect labelled region signals across cases and optimise the region parameters.
    region_cases is a list of (foreign_regions_tsv, truth_json)."""
    labelled = []
    per_case = []
    for fr_tsv, truth_json in region_cases:
        rows = read_tsv(fr_tsv)
        truth = read_truth(truth_json)
        case_labelled = labelled_region_signals(rows, truth)
        labelled.extend(case_labelled)
        per_case.append({'case': os.path.dirname(fr_tsv), 'n_labelled': len(case_labelled),
                         'n_true': sum(1 for it in case_labelled if it['label'])})
    chosen, metrics = optimise_region_params(labelled) if labelled else (None, None)
    return {'n_cases': len(region_cases), 'per_case': per_case,
            'chosen_region_params': chosen, 'region_metrics': metrics}


# ---- benchmark walking + report --------------------------------------------

def discover_cases(benchmark_dir, truth_name='truth.json', suffix='.ins.tsv'):
    """Find (tsv, truth_json) pairs: one per sub-directory containing both a file ending
    in `suffix` (default the insertion table) and the truth file."""
    cases = []
    for root, _dirs, files in os.walk(benchmark_dir):
        if truth_name not in files:
            continue
        matches = [f for f in files if f.endswith(suffix)]
        if not matches:
            continue
        cases.append((os.path.join(root, sorted(matches)[0]),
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
        auc = result['roc']['auc']
        lines.append(f"- ROC AUC: {auc if auc is not None else 'undefined (one labelled class)'}")
        ap = result['pr']['auprc']
        lines.append(f"- PR average precision: {ap if ap is not None else 'undefined (no positives)'}")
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


def render_region_markdown(region_result):
    """Human-readable region-calibration section."""
    lines = ['', '## Foreign-region calibration (weights + thresholds)', '']
    m = region_result.get('region_metrics')
    chosen = region_result.get('chosen_region_params')
    lines.append(f"- Cases with regions: {region_result['n_cases']}")
    if m:
        lines.append(f"- Labelled regions: {m['n_labelled']} ({m['n_true']} true foreign)")
        if m.get('roc_auc') is not None:
            lines.append(f"- ROC AUC: {m['roc_auc']}")
    if chosen:
        lines.append('')
        lines.append('### Chosen region parameters')
        for k in ('region_weight_taxonomy', 'region_weight_composition',
                  'region_mobility_bonus', 'region_nucleotide_bonus',
                  'region_high', 'region_medium', 'region_composition_only_cap'):
            lines.append(f"- {k}: {chosen[k]}")
        if m and m.get('at_default'):
            b = m['at_default']
            lines.append(f"- before (default cap): precision {b['precision']}, recall {b['recall']}, "
                         f"F1 {b['f1']} (tp {b['tp']}, fp {b['fp']}, fn {b['fn']})")
        if m and m.get('at_high'):
            a = m['at_high']
            lines.append(f"- after (calibrated cap): precision {a['precision']}, recall {a['recall']}, "
                         f"F1 {a['f1']} (tp {a['tp']}, fp {a['fp']}, fn {a['fn']})")
    else:
        lines.append('- No labelled foreign regions found (kept documented defaults).')
    return '\n'.join(lines) + '\n'


def write_calibration(chosen, path=None, benchmark_dir=None):
    """Merge chosen thresholds into alienist/_calibration.json (preserving other keys).

    Stamps a `_provenance` block (UTC date, alienist version, benchmark directory,
    and the parameter names written) so the values that decide every foreign call can
    be traced to the run that produced them. `_load_calibration` ignores the
    non-numeric `_provenance` key when overlaying onto the defaults."""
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
    merged = dict(_gf._STAT_DEFAULTS)
    merged.update({k: v for k, v in existing.items() if k in merged})
    problems = _gf.validate_calibration(merged)
    if problems:
        raise ValueError('refusing to write an unsound calibration: '
                         + '; '.join(msg for _k, msg in problems))
    existing['_provenance'] = {
        'tool': 'alienist calibrate',
        'alienist_version': _alienist_version(),
        'timestamp_utc': provenance_module.utc_timestamp(),
        'git_commit': provenance_module.git_commit(),
        'benchmark_dir': benchmark_dir,
        'calibrated_parameters': sorted(k for k in chosen),
    }
    with open(path, 'w') as fh:
        json.dump(existing, fh, indent=2, sort_keys=True)
    _warn_if_overlay_overrides(path, chosen)
    return path


def _warn_if_overlay_overrides(written_path, chosen):
    """The user overlay is loaded after the packaged calibration and wins, so a
    value written to the packaged file can be silently overridden: calibrate
    reported success while parse kept scoring with the overlay's value."""
    overlay = _gf._calibration_overlay_path()
    if os.path.abspath(overlay) == os.path.abspath(written_path) or not os.path.exists(overlay):
        return
    try:
        with open(overlay) as fh:
            overlay_values = json.load(fh)
    except (OSError, ValueError):
        return
    if not isinstance(overlay_values, dict):
        return
    shadowed = sorted(k for k in chosen if k in overlay_values)
    if shadowed:
        print(f'[WARNING] the user calibration overlay {overlay} also sets '
              f'{", ".join(shadowed)} and is loaded last, so parse will use its values, '
              f'not the ones just written to {written_path}', file=sys.stderr)


def _alienist_version():
    try:
        from alienist import __version__
        return __version__
    except ImportError:
        return None


def main(argv=None):
    ap = argparse.ArgumentParser(description='Calibrate insertion-confidence thresholds against a labelled benchmark.')
    ap.add_argument('--benchmark_dir', required=True, help='Directory of benchmark cases (each a sub-dir with a *.ins.tsv and a truth.json)')
    ap.add_argument('--truth_name', default='truth.json', help='Ground-truth filename within each case directory (default: truth.json)')
    ap.add_argument('--output', default=None, help='Write the markdown report here (default: <benchmark_dir>/calibration_report.md)')
    ap.add_argument('--json_output', default=None, help='Also write the full metrics as JSON here')
    ap.add_argument('--write_calibration', action='store_true', help='Write the chosen thresholds to a calibration file so parse uses them (default target: the packaged alienist/_calibration.json; see --calibration_out)')
    ap.add_argument('--calibration_out', default=None, help='Path for --write_calibration. Default: the packaged alienist/_calibration.json; on a read-only install the user overlay (~/.config/alienist/calibration.json or $ALIENIST_CALIBRATION) is used instead, which parse also loads')
    args = ap.parse_args(argv)

    cases = discover_cases(args.benchmark_dir, args.truth_name)
    # region calibration (weights + thresholds) over the .foreign_regions.tsv outputs
    region_cases = discover_cases(args.benchmark_dir, args.truth_name, suffix='.foreign_regions.tsv')
    if not cases and not region_cases:
        # a benchmark directory with nothing usable is an error (matching evaluate's
        # exit contract), so a misconfigured path cannot look like a clean run
        print(f'No benchmark cases (*.ins.tsv/*.foreign_regions.tsv + {args.truth_name}) '
              f'found under {args.benchmark_dir}', file=sys.stderr)
        return 1
    if not cases:
        print(f'No insertion cases (*.ins.tsv + {args.truth_name}) found under {args.benchmark_dir}', file=sys.stderr)
    result = evaluate(cases)
    region_result = evaluate_regions(region_cases) if region_cases else None

    report = render_markdown(result)
    if region_result:
        report += render_region_markdown(region_result)
    out = args.output or os.path.join(args.benchmark_dir, 'calibration_report.md')
    with open(out, 'w') as fh:
        fh.write(report)
    print(report)
    print(f'-> wrote {out}')
    if args.json_output:
        with open(args.json_output, 'w') as fh:
            json.dump({'insertions': result, 'regions': region_result}, fh, indent=2)
        print(f'-> wrote {args.json_output}')
    if args.write_calibration:
        to_write = {}
        # only trust the insertion thresholds with enough labelled data of BOTH classes
        # (a single labelled insertion collapses the max-F1 threshold to 0.0)
        n_ins, n_ins_true = result['n_labelled_insertions'], result['n_true_foreign']
        if (result.get('chosen_thresholds') and n_ins >= _MIN_LABELLED
                and n_ins_true >= 2 and (n_ins - n_ins_true) >= 2):
            to_write.update(result['chosen_thresholds'])
        else:
            print(f'(skipping insertion thresholds: only {n_ins} labelled insertions, '
                  f'{n_ins_true} foreign -- keeping defaults)', file=sys.stderr)
        if (region_result and region_result.get('chosen_region_params')
                and region_result['region_metrics'] and not region_result['region_metrics'].get('insufficient')):
            to_write.update(region_result['chosen_region_params'])
        if to_write:
            from . import global_functions as gf
            try:
                path = write_calibration(to_write, path=args.calibration_out,
                                         benchmark_dir=args.benchmark_dir)
            except OSError:
                # OSError, not PermissionError: a read-only filesystem (the
                # container case this fallback exists for) raises bare
                # OSError/EROFS, which PermissionError does not cover
                if args.calibration_out is not None:
                    print(f'ERROR: cannot write calibration to {args.calibration_out} '
                          '(permission denied)', file=sys.stderr)
                    return 1
                # read-only install (site-packages/container): fall back to the
                # user overlay, which _load_calibration reads on top of the package file
                overlay = gf._calibration_overlay_path()
                # 'or .' so a bare filename in ALIENIST_CALIBRATION (dirname '')
                # does not raise FileNotFoundError
                os.makedirs(os.path.dirname(overlay) or '.', exist_ok=True)
                path = write_calibration(to_write, path=overlay,
                                         benchmark_dir=args.benchmark_dir)
                print('(package calibration file is not writable; wrote the user '
                      'overlay instead)', file=sys.stderr)
            print(f'-> wrote calibrated parameters ({", ".join(sorted(to_write))}) to {path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
