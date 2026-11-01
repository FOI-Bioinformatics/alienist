#!/usr/bin/env python3
"""Quantitative performance evaluation of Alienist against a labelled benchmark.

`calibrate.py` tunes the insertion-confidence threshold but answers only one
question (precision/recall of *reported* foreign insertions over the score grid).
This module measures the three things it does not:

  1. Insertion detection with FALSE NEGATIVES -- truth loci with no overlapping
     reported insertion are counted as missed, so recall is honest.
  2. Organism-assignment accuracy -- per-contig predicted genus/family vs the
     expected organism, plus the assignment_confidence / resolved_rank distribution.
  3. Composition-scan recall -- window-level precision/recall of the FDR-flagged
     anomalous windows against genomic-island truth, reported separately from the
     protein path (this is what quantifies the non-coding blind spot).

A benchmark case is a directory holding one `<basename>.ins.tsv` (and optionally
`<basename>.query.tsv` / `<basename>.composition.tsv`) plus a `truth.json`. The
truth schema is the one `calibrate.read_truth` accepts; `normalise_truth()` here
converts the two shapes shipped in the test data (the GFP `insert_at` form and the
Sakai genomic-island form) into it.

The pure functions take plain data and are unit tested without files or DIAMOND.
"""

import argparse
import json
import os
import sys

from . import calibrate
from alienist.global_functions import read_tsv, parse_coords as _parse_coords
from .calibrate import roc_points, pr_points


# ---- truth normalisation ---------------------------------------------------

def normalise_truth(data, contig=None):
    """Convert the test-data truth shapes into the harness schema
    {"insertions": [{"contig", "start", "end", "foreign"}, ...]}.

    Handles three inputs:
      - already-normalised (has 'insertions'/'foreign'/'loci') -> returned as-is;
      - the GFP form {"insertion": {"insert_at"|"expected_coords_approx", ...}};
      - the genomic-island form {"gis": [{"region"|"genome": [s, e], "id"}], ...}.
    `contig` overrides/sets the contig name every locus is keyed to (the test-data
    JSONs name a source accession that differs from Alienist's query contig name).
    """
    # a bare list of loci is the shape calibrate.read_truth documents and accepts;
    # treat it the same here instead of silently reporting zero truth
    if isinstance(data, list):
        data = {'insertions': data}
    if isinstance(data, dict) and any(k in data for k in ('insertions', 'foreign', 'loci')):
        if contig:
            for locus in (data.get('insertions') or data.get('foreign') or data.get('loci')):
                locus.setdefault('contig', contig)
        return data

    insertions = []
    if isinstance(data, dict) and 'insertion' in data:
        ins = data['insertion']
        coords = ins.get('expected_coords_approx')
        if coords:
            start, end = int(coords[0]), int(coords[1])
        else:
            at = int(ins['insert_at'])
            start, end = at, at + int(ins.get('insert_len', 1))
        insertions.append({'contig': contig, 'start': start, 'end': end,
                           'foreign': bool(ins.get('expected_family_foreign', True))})
    elif isinstance(data, dict) and 'gis' in data:
        for gi in data['gis']:
            span = gi.get('region') or gi.get('genome')
            insertions.append({'contig': contig, 'start': int(span[0]), 'end': int(span[1]),
                               'foreign': True, 'id': gi.get('id', '')})
    return {'insertions': insertions}


# ---- 1. insertion detection (FN-aware) -------------------------------------

def _overlap_bp(a_start, a_end, b_start, b_end):
    """Overlap of two inclusive coordinate ranges, in bp. <= 0 means disjoint.

    One rule for all three metrics below. They previously used two: an explicit
    bp count here and an implicit `not (e < s or s > e)` elsewhere. Those agree
    exactly at min_overlap=1, but only one of them could express a stricter
    requirement, which is why min_overlap was accepted and ignored by two of the
    three.
    """
    return min(a_end, b_end) - max(a_start, b_start) + 1



def detection_metrics(ins_rows, truth, min_overlap=1):
    """Coordinate-level precision/recall/F1 that counts missed truth loci as FN.

    A reported insertion is a true positive if it overlaps a foreign truth locus; a
    false positive if it overlaps no foreign locus on a contig that has truth. A
    foreign truth locus with no overlapping reported insertion is a false negative.
    Also returns mean boundary overlap fraction (Jaccard) over matched pairs.
    """
    # only rows Alienist actually calls foreign are positive detections; rows it
    # reports but labels native are not foreign-positives (so they are not FPs).
    reported = []
    for row in ins_rows:
        # default False: a row from a schema without the column must not be
        # counted as a foreign detection it never claimed to be
        if str(row.get('foreign_insertion', 'False')).strip() != 'True':
            continue
        contig = row.get('ins_loci_name', '')
        coords = _parse_coords(row.get('ins_loci_coordinates', ''))
        if coords is not None:
            reported.append((contig, coords))

    foreign_loci = [(c, s, e) for c, loci in truth.items() for (s, e, f) in loci if f]
    matched_truth = set()
    jaccards = []
    tp = fp = 0
    for contig, coords in reported:
        hit = None
        for i, (tc, ts, te) in enumerate(foreign_loci):
            if tc != contig:
                continue
            overlap = _overlap_bp(coords[0], coords[1], ts, te)
            if overlap >= min_overlap:
                hit = i
                union = max(coords[1], te) - min(coords[0], ts) + 1
                jaccards.append(overlap / union if union else 0.0)
                break
        if hit is not None:
            tp += 1
            matched_truth.add(hit)
        elif contig in truth:
            fp += 1
    fn = len(foreign_loci) - len(matched_truth)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    return {'tp': tp, 'fp': fp, 'fn': fn, 'precision': round(precision, 4),
            'recall': round(recall, 4), 'f1': round(f1, 4),
            'mean_overlap_jaccard': round(sum(jaccards) / len(jaccards), 4) if jaccards else None,
            'n_truth_foreign': len(foreign_loci)}


# ---- 2. organism-assignment accuracy ---------------------------------------

def assignment_metrics(query_rows, expected_genus=None, expected_family=None):
    """Genus/family accuracy of the per-contig organism calls, plus the
    confidence/rank distribution. Expected genus/family come from the case truth;
    when absent, only the distributions are reported."""
    n = len(query_rows)
    conf_dist, rank_dist = {}, {}
    genus_hit = fam_hit = scored = 0
    for r in query_rows:
        conf_dist[r.get('assignment_confidence', '')] = conf_dist.get(r.get('assignment_confidence', ''), 0) + 1
        rank_dist[r.get('resolved_rank', '')] = rank_dist.get(r.get('resolved_rank', ''), 0) + 1
        if expected_genus or expected_family:
            scored += 1
            if expected_genus and r.get('genus', '') == expected_genus:
                genus_hit += 1
            if expected_family and r.get('family', '') == expected_family:
                fam_hit += 1
    out = {'n_contigs': n, 'confidence_distribution': conf_dist, 'rank_distribution': rank_dist}
    if scored:
        out['genus_accuracy'] = round(genus_hit / scored, 4) if expected_genus else None
        out['family_accuracy'] = round(fam_hit / scored, 4) if expected_family else None
    return out


# ---- 3. composition-scan recall vs GI truth --------------------------------

def composition_metrics(comp_rows, truth, min_overlap=1):
    """Window-level precision/recall of FDR-flagged anomalous windows against the
    foreign truth loci. Measures the protein-independent scan on its own terms.

    min_overlap is the minimum overlap in bp for a window to count as on-truth.
    At the default of 1 this is the any-overlap rule the function used before,
    so default output is unchanged; a larger value stops a window that clips an
    island by a few bp from counting as a recovery.
    """
    foreign_loci = [(c, s, e) for c, loci in truth.items() for (s, e, f) in loci if f]
    anomalous = []
    for r in comp_rows:
        if str(r.get('anomalous', '')).strip() != 'True':
            continue
        coords = None
        try:
            coords = (int(r['start']), int(r['end']))
        except (KeyError, ValueError):
            continue
        anomalous.append((r.get('contig', ''), coords))

    matched_truth = set()
    tp = fp = 0
    for contig, (ws, we) in anomalous:
        hit = None
        for i, (tc, ts, te) in enumerate(foreign_loci):
            if tc == contig and _overlap_bp(ws, we, ts, te) >= min_overlap:
                hit = i
                break
        if hit is not None:
            tp += 1
            matched_truth.add(hit)
        else:
            fp += 1
    fn = len(foreign_loci) - len(matched_truth)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    return {'n_anomalous_windows': len(anomalous), 'windows_on_truth': tp,
            'windows_off_truth': fp, 'islands_recovered': len(matched_truth),
            'n_truth_islands': len(foreign_loci),
            'window_precision': round(precision, 4), 'island_recall': round(recall, 4)}


# ---- 4. unified foreign-region caller vs GI truth --------------------------

def foreign_region_metrics(region_rows, truth, called_only=True):
    """FN-aware precision/recall/F1 of the unified foreign-region caller
    (.foreign_regions.tsv) against the foreign truth loci. This is the metric that
    quantifies the detection breadth the insertion-only path lacks: a called region
    is a true positive if it overlaps a foreign truth locus, a false positive if it
    overlaps none on a contig that has truth, and a foreign truth locus with no
    overlapping called region is a false negative. `called_only` counts only
    high/medium calls as positive detections."""
    foreign_loci = [(c, s, e) for c, loci in truth.items() for (s, e, f) in loci if f]
    called = []
    for r in region_rows:
        if called_only and str(r.get('call', '')).strip() not in ('high', 'medium'):
            continue
        coords = _parse_coords(f"{r.get('start', '')}-{r.get('end', '')}")
        if coords is not None:
            called.append((r.get('contig', ''), coords))

    matched = set()
    tp = fp = 0
    for contig, (rs, re_) in called:
        hit = None
        for i, (tc, ts, te) in enumerate(foreign_loci):
            if tc == contig and not (re_ < ts or rs > te):
                hit = i
                break
        if hit is not None:
            tp += 1
            matched.add(hit)
        elif contig in truth:
            fp += 1
    fn = len(foreign_loci) - len(matched)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    return {'n_regions': len(region_rows), 'n_called': len(called),
            'tp': tp, 'fp': fp, 'fn': fn, 'islands_recovered': len(matched),
            'n_truth_foreign': len(foreign_loci), 'precision': round(precision, 4),
            'recall': round(recall, 4), 'f1': round(f1, 4)}


# ---- case + benchmark orchestration ----------------------------------------

def evaluate_case(case_dir, basename=None, truth_name='truth.json'):
    """Run all three metric families on one benchmark case directory."""
    files = os.listdir(case_dir)
    if basename is None:
        ins = sorted(f for f in files if f.endswith('.ins.tsv'))
        basename = ins[0][:-len('.ins.tsv')] if ins else 'out'
    truth_path = os.path.join(case_dir, truth_name)
    raw = json.load(open(truth_path)) if os.path.exists(truth_path) else {'insertions': []}
    # the contig the truth maps to: prefer an explicit field, else the case's one
    # contig. Keying every truth locus to the contig of the FIRST .ins.tsv row
    # was silent mis-scoring on a multi-contig case: whenever the first reported
    # insertion sat on another contig, recall became 0 and every call a false
    # positive, with nothing said. The fallback is now used only when the case
    # names exactly one contig; otherwise the truth must say.
    contig = raw.get('contig') if isinstance(raw, dict) else None
    ins_rows = read_tsv(os.path.join(case_dir, basename + '.ins.tsv'))
    if contig is None:
        contigs = {r.get('ins_loci_name') for r in ins_rows if r.get('ins_loci_name')}
        contigs |= {r.get('query') for r in read_tsv(os.path.join(case_dir, basename + '.query.tsv'))
                    if r.get('query')}
        if len(contigs) == 1:
            contig = next(iter(contigs))
        elif len(contigs) > 1 and _truth_needs_contig(raw):
            raise ValueError(
                f'{truth_path}: the truth names no contig and the case has '
                f'{len(contigs)} contigs ({", ".join(sorted(contigs)[:5])}...); add a '
                f'"contig" field to the truth file or to each locus')
    truth = read_truth_normalised(raw, contig)

    result = {'case': os.path.basename(case_dir.rstrip('/')), 'basename': basename}
    result['detection'] = detection_metrics(ins_rows, truth)
    scored = calibrate.labelled_scores(ins_rows, truth)
    result['confidence_roc_auc'] = roc_points(scored)['auc'] if scored else None
    result['confidence_pr_auprc'] = pr_points(scored)['auprc'] if scored else None

    qpath = os.path.join(case_dir, basename + '.query.tsv')
    if os.path.exists(qpath):
        exp = raw.get('expected') if isinstance(raw, dict) else None
        result['assignment'] = assignment_metrics(
            read_tsv(qpath),
            expected_genus=(exp or {}).get('genus'),
            expected_family=(exp or {}).get('family'))

    cpath = os.path.join(case_dir, basename + '.composition.tsv')
    if os.path.exists(cpath):
        result['composition'] = composition_metrics(read_tsv(cpath), truth)

    rpath = os.path.join(case_dir, basename + '.region_taxonomy.tsv')
    if os.path.exists(rpath):
        result['region_taxonomy'] = region_taxonomy_metrics(read_tsv(rpath), truth)

    frpath = os.path.join(case_dir, basename + '.foreign_regions.tsv')
    if os.path.exists(frpath):
        result['foreign_regions'] = foreign_region_metrics(read_tsv(frpath), truth)
    return result


def _truth_needs_contig(raw):
    """Whether any truth locus would be keyed to the fallback contig (no contig
    of its own). Loci that already carry one need no fallback."""
    if isinstance(raw, list):
        return any(not locus.get('contig') for locus in raw if isinstance(locus, dict))
    if not isinstance(raw, dict):
        return False
    loci = raw.get('insertions') or raw.get('foreign') or raw.get('loci')
    if loci is not None:
        return any(not locus.get('contig') for locus in loci if isinstance(locus, dict))
    # the GFP and genomic-island shapes carry no contig at all
    return 'insertion' in raw or 'gis' in raw


def read_truth_normalised(raw, contig):
    """normalise_truth() then read_truth() -> {contig: [(s, e, foreign)]}."""
    norm = normalise_truth(raw, contig)
    # read_truth expects a file; inline its logic over the normalised dict
    truth = {}
    for locus in norm.get('insertions', []):
        c = str(locus.get('contig') or contig or '')
        s, e = int(locus['start']), int(locus['end'])
        truth.setdefault(c, []).append((min(s, e), max(s, e), bool(locus.get('foreign', True))))
    return truth


def render_markdown(results):
    lines = ['# Alienist performance evaluation', '']
    for r in results:
        d = r['detection']
        lines.append(f"## {r['case']}")
        lines.append(f"- Detection: precision {d['precision']}, recall {d['recall']}, "
                     f"F1 {d['f1']} (tp {d['tp']}, fp {d['fp']}, fn {d['fn']}; "
                     f"{d['n_truth_foreign']} truth foreign loci)")
        if d['mean_overlap_jaccard'] is not None:
            lines.append(f"- Boundary overlap (Jaccard): {d['mean_overlap_jaccard']}")
        if r.get('confidence_roc_auc') is not None or r.get('confidence_pr_auprc') is not None:
            auc = r.get('confidence_roc_auc')
            ap = r.get('confidence_pr_auprc')
            lines.append(f"- Confidence ROC AUC: {auc if auc is not None else 'undefined (one labelled class)'}, "
                         f"PR average precision: {ap if ap is not None else 'undefined (no positives)'}")
        if 'assignment' in r:
            a = r['assignment']
            lines.append(f"- Assignment: {a['n_contigs']} contigs; "
                         f"genus acc {a.get('genus_accuracy')}, family acc {a.get('family_accuracy')}; "
                         f"confidence {a['confidence_distribution']}")
        if 'composition' in r:
            c = r['composition']
            lines.append(f"- Composition scan: {c['islands_recovered']}/{c['n_truth_islands']} "
                         f"islands recovered, window precision {c['window_precision']} "
                         f"({c['windows_on_truth']}/{c['n_anomalous_windows']} on truth)")
        if 'foreign_regions' in r:
            fr = r['foreign_regions']
            lines.append(f"- Foreign regions (fused): precision {fr['precision']}, recall {fr['recall']}, "
                         f"F1 {fr['f1']} ({fr['islands_recovered']}/{fr['n_truth_foreign']} loci recovered; "
                         f"tp {fr['tp']}, fp {fr['fp']}, fn {fr['fn']})")
        if 'region_taxonomy' in r:
            t = r['region_taxonomy']
            lines.append(f"- Nucleotide layer: {t['n_classified']}/{t['n_regions']} regions classified; "
                         f"foreign identified on truth {t['foreign_identified_on_truth']}/{t['regions_on_truth']} "
                         f"(rate {t['island_identification_rate']})")
        lines.append('')
    return '\n'.join(lines) + '\n'


def region_taxonomy_metrics(region_rows, truth, min_overlap=1):
    """Score the nucleotide layer (.region_taxonomy.tsv) against foreign truth loci:
    of the regions that overlap a foreign truth locus, how many did the classifier
    assign a foreign-to-host taxon (recall of 'identified the foreign region'). Also
    reports overall classification rate. region_rows are dicts from read_tsv.

    min_overlap is the minimum overlap in bp for a region to count as on-truth;
    the default of 1 is the any-overlap rule used before, so default output is
    unchanged.
    """
    foreign_loci = [(c, s, e) for c, loci in truth.items() for (s, e, f) in loci if f]
    on_truth = identified = classified = 0
    for r in region_rows:
        coords = _parse_coords(f"{r.get('start','')}-{r.get('end','')}")
        if r.get('reason') == 'ok' and r.get('assigned_taxon'):
            classified += 1
        if coords is None:
            continue
        contig = r.get('contig', '')
        hit = any(tc == contig and _overlap_bp(coords[0], coords[1], ts, te) >= min_overlap
                  for (tc, ts, te) in foreign_loci)
        if hit:
            on_truth += 1
            if r.get('host_relation') == 'foreign' and r.get('assigned_taxon'):
                identified += 1
    return {'n_regions': len(region_rows), 'n_classified': classified,
            'regions_on_truth': on_truth, 'foreign_identified_on_truth': identified,
            'island_identification_rate': round(identified / on_truth, 4) if on_truth else None}


def composition_config_sweep(sequence, gi_loci, configs=None):
    """Compare composition-scan configs (Track A: SigHunt/Alien_hunter-inspired) on one
    contig against genomic-island truth. gi_loci is a list of (start, end). Returns a
    list of {config, islands_recovered, n_islands, window_precision, n_anomalous},
    reusing the same window/island overlap rule as composition_metrics."""
    from . import global_functions as gf
    if configs is None:
        configs = [
            ('contig', {}),
            ('contig+informative', {'informative': True}),
            ('local', {'background': 'local'}),
            ('local+informative', {'background': 'local', 'informative': True}),
            ('contig+dias', {'score': 'dias'}),
        ]
    out = []
    for name, kw in configs:
        res = gf.composition_anomalies(str(sequence), **kw)
        gf.fdr_label_windows(res['windows'])
        anomalous = [w for w in res['windows'] if w['anomalous']]
        recovered, on = set(), 0
        for w in anomalous:
            for i, (a, b) in enumerate(gi_loci):
                if not (w['end'] < a or w['start'] > b):
                    recovered.add(i); on += 1; break
        out.append({'config': name, 'islands_recovered': len(recovered),
                    'n_islands': len(gi_loci), 'n_anomalous': len(anomalous),
                    'window_precision': round(on / len(anomalous), 4) if anomalous else 0.0})
    return out


def discover_cases(benchmark_dir, truth_name='truth.json'):
    cases = []
    for root, _dirs, files in os.walk(benchmark_dir):
        if truth_name in files and any(f.endswith('.ins.tsv') for f in files):
            cases.append(root)
    return sorted(cases)


def main(argv=None):
    ap = argparse.ArgumentParser(description='Evaluate Alienist detection/assignment/composition performance against a labelled benchmark.')
    ap.add_argument('--benchmark_dir', required=True, help='Directory of benchmark cases (each a sub-dir with a *.ins.tsv and a truth.json)')
    ap.add_argument('--truth_name', default='truth.json', help='Ground-truth filename within each case directory (default: truth.json)')
    ap.add_argument('--output', default=None, help='Markdown report path (default: <benchmark_dir>/evaluation_report.md)')
    ap.add_argument('--json_output', default=None, help='Also write the full metrics as JSON here')
    args = ap.parse_args(argv)

    cases = discover_cases(args.benchmark_dir, args.truth_name)
    if not cases:
        print(f'No benchmark cases (*.ins.tsv + {args.truth_name}) found under {args.benchmark_dir}', file=sys.stderr)
        return 1
    # one case whose truth cannot be read is reported and skipped, not allowed to
    # stop every other case; the exit code says a case failed
    results, failed = [], []
    for c in cases:
        try:
            results.append(evaluate_case(c, truth_name=args.truth_name))
        except (ValueError, KeyError, OSError) as exc:
            print(f'ERROR: case {c}: {exc}', file=sys.stderr)
            failed.append({'case': os.path.basename(c.rstrip('/')), 'error': str(exc)})
    report = render_markdown(results)
    if failed:
        report += '\n## Cases not evaluated\n\n' + ''.join(
            f"- {f['case']}: {f['error']}\n" for f in failed)
    out = args.output or os.path.join(args.benchmark_dir, 'evaluation_report.md')
    with open(out, 'w') as fh:
        fh.write(report)
    print(report)
    print(f'-> wrote {out}')
    if args.json_output:
        with open(args.json_output, 'w') as fh:
            json.dump(results, fh, indent=2)
        print(f'-> wrote {args.json_output}')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
