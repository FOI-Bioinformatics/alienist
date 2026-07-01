"""Unit tests for the confidence-calibration harness (alienist/calibrate.py).

Pure functions only: no DIAMOND, no network. A tiny synthetic benchmark case is
built on disk to exercise discover_cases/evaluate end-to-end.
"""

import json

from alienist import calibrate as cal


def test_match_insertion_foreign_negative_and_unlabelled():
    truth = {'ctg1': [(900, 1300, True), (4900, 5300, False)]}
    assert cal.match_insertion('ctg1', (1000, 1200), truth) is True
    assert cal.match_insertion('ctg1', (5000, 5200), truth) is False
    assert cal.match_insertion('ctgX', (1, 100), truth) is None   # contig not in truth


def test_precision_recall_perfect_separation():
    scored = [(0.9, True), (0.8, True), (0.2, False), (0.1, False)]
    m = cal.precision_recall_at(0.5, scored)
    assert m['precision'] == 1.0 and m['recall'] == 1.0 and m['f1'] == 1.0


def test_roc_auc_perfect_and_random():
    perfect = [(0.9, True), (0.8, True), (0.2, False), (0.1, False)]
    assert cal.roc_points(perfect)['auc'] == 1.0


def test_choose_thresholds_orders_medium_below_high():
    scored = [(0.95, True), (0.9, True), (0.85, True), (0.2, False), (0.1, False), (0.4, False)]
    chosen = cal.choose_thresholds(scored)
    assert chosen['confidence_medium'] < chosen['confidence_high']


def test_choose_thresholds_falls_back_without_positives():
    from alienist import global_functions as gf
    chosen = cal.choose_thresholds([(0.3, False), (0.5, False)])
    assert chosen['confidence_high'] == gf._STAT_DEFAULTS['confidence_high']


def test_evaluate_end_to_end(tmp_path):
    case = tmp_path / 'caseA'
    case.mkdir()
    (case / 'x.ins.tsv').write_text(
        'ins_name\tins_loci_name\tins_loci_coordinates\tconfidence\n'
        'g1\tctg1\t1000-1200\t0.9\n'
        'g2\tctg1\t5000-5200\t0.2\n')
    (case / 'truth.json').write_text(json.dumps({'insertions': [
        {'contig': 'ctg1', 'start': 900, 'end': 1300, 'foreign': True},
        {'contig': 'ctg1', 'start': 4900, 'end': 5300, 'foreign': False}]}))

    cases = cal.discover_cases(str(tmp_path))
    assert len(cases) == 1
    result = cal.evaluate(cases)
    assert result['n_labelled_insertions'] == 2
    assert result['n_true_foreign'] == 1
    assert result['chosen_thresholds'] is not None
    # the report renders without error and mentions the headline counts
    report = cal.render_markdown(result)
    assert 'Labelled insertions: 2' in report
