"""Unit tests for the performance-evaluation harness (alienist/evaluate.py).

Pure functions only: no DIAMOND, no network.
"""

import json

from alienist import evaluate as ev


# ---- truth normalisation ---------------------------------------------------

def test_normalise_gfp_form():
    raw = {'insertion': {'insert_at': 206867, 'insert_len': 714,
                         'expected_coords_approx': [206867, 207581],
                         'expected_family_foreign': True}}
    norm = ev.normalise_truth(raw, contig='ctgX')
    assert norm['insertions'] == [{'contig': 'ctgX', 'start': 206867, 'end': 207581, 'foreign': True}]


def test_normalise_gi_form():
    raw = {'gis': [{'id': 'GI_5', 'region': [67198, 75767]},
                   {'id': 'GI_6', 'genome': [1175952, 1200440]}]}
    norm = ev.normalise_truth(raw, contig='sakai')
    assert len(norm['insertions']) == 2
    assert norm['insertions'][0]['start'] == 67198 and norm['insertions'][0]['foreign'] is True


def test_normalise_passthrough_sets_contig():
    raw = {'insertions': [{'start': 10, 'end': 20, 'foreign': True}]}
    norm = ev.normalise_truth(raw, contig='c1')
    assert norm['insertions'][0]['contig'] == 'c1'


def test_normalise_bare_list_matches_calibrate_shape():
    # calibrate.read_truth documents and accepts a bare list of loci; evaluate
    # must not silently report zero truth for the same file
    raw = [{'start': 10, 'end': 20, 'foreign': True}]
    norm = ev.normalise_truth(raw, contig='c1')
    assert norm['insertions'] == [{'contig': 'c1', 'start': 10, 'end': 20, 'foreign': True}]


# ---- detection (FN-aware) --------------------------------------------------

def _ins(contig, coords, conf='0.9'):
    return {'ins_loci_name': contig, 'ins_loci_coordinates': coords, 'confidence': conf,
            'foreign_insertion': 'True'}


def test_detection_counts_false_negative():
    truth = {'c1': [(1000, 2000, True), (5000, 6000, True)]}  # two foreign loci
    rows = [_ins('c1', '1000-1900')]                          # only one detected
    m = ev.detection_metrics(rows, truth)
    assert m['tp'] == 1 and m['fn'] == 1 and m['fp'] == 0
    assert m['recall'] == 0.5 and m['precision'] == 1.0


def test_detection_counts_false_positive():
    truth = {'c1': [(1000, 2000, True)]}
    rows = [_ins('c1', '1000-1900'), _ins('c1', '8000-8500')]  # second overlaps nothing
    m = ev.detection_metrics(rows, truth)
    assert m['tp'] == 1 and m['fp'] == 1 and m['fn'] == 0


def test_detection_row_without_foreign_column_is_not_a_detection():
    # a row from an older/foreign-less schema must not be counted as a foreign
    # positive it never claimed to be
    truth = {'c1': [(1000, 2000, True)]}
    rows = [{'ins_loci_name': 'c1', 'ins_loci_coordinates': '8000-8500'}]
    m = ev.detection_metrics(rows, truth)
    assert m['fp'] == 0 and m['fn'] == 1


def test_detection_boundary_jaccard():
    truth = {'c1': [(1000, 2000, True)]}
    rows = [_ins('c1', '1000-2000')]  # exact match -> Jaccard 1.0
    m = ev.detection_metrics(rows, truth)
    assert m['mean_overlap_jaccard'] == 1.0


# ---- assignment ------------------------------------------------------------

def test_assignment_accuracy_and_distribution():
    rows = [{'genus': 'Escherichia', 'family': 'Enterobacteriaceae',
             'assignment_confidence': 'high', 'resolved_rank': 'genus'},
            {'genus': 'Klebsiella', 'family': 'Enterobacteriaceae',
             'assignment_confidence': 'low', 'resolved_rank': 'family'}]
    m = ev.assignment_metrics(rows, expected_genus='Escherichia', expected_family='Enterobacteriaceae')
    assert m['genus_accuracy'] == 0.5 and m['family_accuracy'] == 1.0
    assert m['confidence_distribution'] == {'high': 1, 'low': 1}


# ---- composition scan ------------------------------------------------------

def test_composition_recall_vs_islands():
    truth = {'sk': [(1000, 5000, True), (20000, 25000, True), (40000, 45000, True)]}
    comp = [
        {'contig': 'sk', 'start': '1500', 'end': '6500', 'anomalous': 'True'},   # hits island 1
        {'contig': 'sk', 'start': '21000', 'end': '26000', 'anomalous': 'True'}, # hits island 2
        {'contig': 'sk', 'start': '90000', 'end': '95000', 'anomalous': 'True'}, # off-target
        {'contig': 'sk', 'start': '2000', 'end': '3000', 'anomalous': 'False'},  # not flagged
    ]
    m = ev.composition_metrics(comp, truth)
    assert m['islands_recovered'] == 2 and m['n_truth_islands'] == 3
    assert m['windows_on_truth'] == 2 and m['windows_off_truth'] == 1
    assert m['window_precision'] == round(2 / 3, 4)


# ---- unified foreign-region caller -----------------------------------------

def test_foreign_region_metrics_fn_aware():
    truth = {'c1': [(1000, 2000, True), (5000, 6000, True)]}   # two foreign loci
    rows = [
        {'contig': 'c1', 'start': '1100', 'end': '1900', 'call': 'high'},   # hits locus 1
        {'contig': 'c1', 'start': '8000', 'end': '8500', 'call': 'medium'}, # off-target -> FP
        {'contig': 'c1', 'start': '5200', 'end': '5400', 'call': 'low'},    # locus 2 but low -> not counted
    ]
    m = ev.foreign_region_metrics(rows, truth)
    assert m['tp'] == 1 and m['fp'] == 1 and m['fn'] == 1   # locus 2 missed (only a low call)
    assert m['islands_recovered'] == 1 and m['n_truth_foreign'] == 2
    assert m['recall'] == 0.5 and m['precision'] == 0.5


# ---- end to end ------------------------------------------------------------

def test_region_taxonomy_metrics():
    truth = {'c1': [(60000, 66000, True)]}
    rows = [
        {'contig': 'c1', 'start': '60001', 'end': '66000', 'assigned_taxon': 'Bacillus subtilis',
         'host_relation': 'foreign', 'reason': 'ok'},               # on truth, foreign -> identified
        {'contig': 'c1', 'start': '1', 'end': '5000', 'assigned_taxon': 'Escherichia coli',
         'host_relation': 'host', 'reason': 'ok'},                  # off truth, host
    ]
    m = ev.region_taxonomy_metrics(rows, truth)
    assert m['n_classified'] == 2
    assert m['regions_on_truth'] == 1 and m['foreign_identified_on_truth'] == 1
    assert m['island_identification_rate'] == 1.0


def test_evaluate_case_end_to_end(tmp_path):
    case = tmp_path / 'gfp'
    case.mkdir()
    (case / 'g.ins.tsv').write_text(
        'ins_loci_name\tins_loci_coordinates\tconfidence\tforeign_insertion\n'
        'spike\t206868-207581\t0.99\tTrue\n')
    (case / 'truth.json').write_text(json.dumps(
        {'insertion': {'expected_coords_approx': [206867, 207581], 'expected_family_foreign': True}}))
    res = ev.evaluate_case(str(case))
    assert res['detection']['recall'] == 1.0 and res['detection']['tp'] == 1
    md = ev.render_markdown([res])
    assert 'Detection: precision' in md


# ---- min_overlap is honoured by all three metrics --------------------------
#
# composition_metrics and region_taxonomy_metrics used to accept min_overlap and
# ignore it, so a caller asking for a stricter match silently got the loosest
# one. The parameter now means the same thing in all three.

def test_overlap_bp_matches_the_any_overlap_rule_at_one():
    # the equivalence the neutrality of this change rests on, over a small sweep
    for a in range(8):
        for b in range(a, 8):
            for c in range(8):
                for d in range(c, 8):
                    any_ovl = not (b < c or a > d)
                    assert (ev._overlap_bp(a, b, c, d) >= 1) == any_ovl


def test_composition_min_overlap_rejects_a_marginal_window():
    # window 900-1000 clips the island 1000-2000 by exactly 1 bp
    comp = [{'contig': 'c1', 'start': '900', 'end': '1000', 'anomalous': 'True'}]
    truth = {'c1': [(1000, 2000, True)]}
    assert ev.composition_metrics(comp, truth)['islands_recovered'] == 1
    assert ev.composition_metrics(comp, truth, min_overlap=1)['islands_recovered'] == 1
    # asking for 50 bp of real overlap rejects it, and it becomes a false positive
    strict = ev.composition_metrics(comp, truth, min_overlap=50)
    assert strict['islands_recovered'] == 0
    assert strict['windows_off_truth'] == 1


def test_region_taxonomy_min_overlap_rejects_a_marginal_region():
    rows = [{'contig': 'c1', 'start': '900', 'end': '1000', 'reason': 'ok',
             'assigned_taxon': 'Bacillus phage SPP1', 'host_relation': 'foreign'}]
    truth = {'c1': [(1000, 2000, True)]}
    assert ev.region_taxonomy_metrics(rows, truth)['regions_on_truth'] == 1
    assert ev.region_taxonomy_metrics(rows, truth, min_overlap=50)['regions_on_truth'] == 0


def test_detection_min_overlap_rejects_a_marginal_insertion():
    rows = [{'foreign_insertion': 'True', 'ins_loci_name': 'c1',
             'ins_loci_coordinates': '900-1000'}]
    truth = {'c1': [(1000, 2000, True)]}
    assert ev.detection_metrics(rows, truth)['tp'] == 1
    assert ev.detection_metrics(rows, truth, min_overlap=50)['tp'] == 0


def test_truth_without_contig_is_refused_on_a_multi_contig_case(tmp_path):
    """A8: every truth locus was keyed to the contig of the FIRST .ins.tsv row,
    so a multi-contig case whose first insertion sat elsewhere scored recall 0
    and all false positives, silently."""
    import json
    import pytest
    from alienist import evaluate
    d = tmp_path
    (d / 'x.ins.tsv').write_text(
        'ins_name\tins_loci_name\tins_loci_coordinates\tforeign_insertion\tconfidence\n'
        'A\tctgB\t100-200\tTrue\t0.9\n'
        'B\tctgA\t100-200\tTrue\t0.9\n')
    (d / 'truth.json').write_text(json.dumps({'gis': [{'region': [100, 200], 'id': 'g1'}]}))
    with pytest.raises(ValueError, match='names no contig'):
        evaluate.evaluate_case(str(d), basename='x')
    # a single-contig case still takes the fallback
    (d / 'x.ins.tsv').write_text(
        'ins_name\tins_loci_name\tins_loci_coordinates\tforeign_insertion\tconfidence\n'
        'A\tctgA\t100-200\tTrue\t0.9\n')
    r = evaluate.evaluate_case(str(d), basename='x')
    assert r['detection']['tp'] == 1
    # loci that carry their own contig need no fallback
    (d / 'x.ins.tsv').write_text(
        'ins_name\tins_loci_name\tins_loci_coordinates\tforeign_insertion\tconfidence\n'
        'A\tctgB\t100-200\tTrue\t0.9\n'
        'B\tctgA\t100-200\tTrue\t0.9\n')
    (d / 'truth.json').write_text(json.dumps(
        {'insertions': [{'contig': 'ctgA', 'start': 100, 'end': 200, 'foreign': True}]}))
    r = evaluate.evaluate_case(str(d), basename='x')
    assert r['detection']['tp'] == 1


def test_one_unreadable_case_does_not_stop_the_benchmark(tmp_path, capsys):
    """Audit 2026-11-01 L12: a truth file without a contig on a multi-contig case
    raised, and the whole evaluate run stopped."""
    good = tmp_path / 'good'; good.mkdir()
    (good / 'g.ins.tsv').write_text('ins_loci_name\tins_loci_coordinates\tconfidence\tforeign_insertion\n'
                                    'spike\t100-200\t0.99\tTrue\n')
    (good / 'truth.json').write_text(json.dumps({'gis': [{'region': [100, 200]}]}))
    bad = tmp_path / 'bad'; bad.mkdir()
    (bad / 'b.ins.tsv').write_text('ins_loci_name\tins_loci_coordinates\tconfidence\tforeign_insertion\n'
                                   'c1\t100-200\t0.9\tTrue\nc2\t300-400\t0.9\tTrue\n')
    (bad / 'truth.json').write_text(json.dumps({'gis': [{'region': [100, 200]}]}))
    rc = ev.main(['--benchmark_dir', str(tmp_path), '--output', str(tmp_path / 'r.md')])
    report = (tmp_path / 'r.md').read_text()
    assert rc == 1
    assert '## good' in report and 'Cases not evaluated' in report and 'bad' in report
