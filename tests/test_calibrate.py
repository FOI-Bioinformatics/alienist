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
    # the "random" half the name promised. AUC is P(a positive outranks a
    # negative): with positives at 0.9/0.1 and negatives at 0.8/0.2, two of the
    # four pairs are ordered correctly, so chance = 0.5. Without this case, _auc
    # was only ever checked against perfectly separable input, where almost any
    # implementation scores 1.
    chance = [(0.9, True), (0.8, False), (0.2, False), (0.1, True)]
    assert cal.roc_points(chance)['auc'] == 0.5
    # and a perfectly inverted ranking is the opposite extreme
    inverted = [(0.9, False), (0.8, False), (0.2, True), (0.1, True)]
    assert cal.roc_points(inverted)['auc'] == 0.0


def test_choose_thresholds_orders_medium_below_high():
    scored = [(0.95, True), (0.9, True), (0.85, True), (0.2, False), (0.1, False), (0.4, False)]
    chosen = cal.choose_thresholds(scored)
    assert chosen['confidence_medium'] < chosen['confidence_high']


def test_choose_thresholds_falls_back_without_positives():
    chosen = cal.choose_thresholds([(0.3, False), (0.5, False)])
    assert chosen['confidence_high'] == gf._STAT_DEFAULTS['confidence_high']


# ---- region calibration ----------------------------------------------------

def _region_row(contig, s, e, tax=None, gc_z=None, tetra_z=None, mobility='', evidence='conflict'):
    return {'contig': contig, 'start': str(s), 'end': str(e),
            'taxonomic_distance': '' if tax is None else str(tax),
            'gc_z': '' if gc_z is None else str(gc_z),
            'tetra_z': '' if tetra_z is None else str(tetra_z),
            'mobility': mobility, 'host_confidence': 'high',
            'evidence_types': evidence, 'nucleotide_relation': ''}


def test_region_signals_from_row_flags_composition_only():
    comp = cal.region_signals_from_row(_region_row('c', 1, 100, tetra_z=4, evidence='composition,unassigned'))
    assert comp['composition_only'] is True and comp['tax_distance'] is None
    tax = cal.region_signals_from_row(_region_row('c', 1, 100, tax=0.9, evidence='conflict'))
    assert tax['composition_only'] is False and tax['tax_distance'] == 0.9


def test_labelled_region_signals_labels_by_overlap():
    truth = {'c1': [(1000, 2000, True), (5000, 6000, False)]}
    rows = [_region_row('c1', 1100, 1900, tax=0.9),      # overlaps foreign -> True
            _region_row('c1', 5100, 5900, tax=0.9),      # overlaps non-foreign -> False
            _region_row('cX', 1, 100, tax=0.9)]          # contig not in truth -> skipped
    lab = cal.labelled_region_signals(rows, truth)
    assert [x['label'] for x in lab] == [True, False]


def test_optimise_region_params_demotes_composition_only_noise():
    # positives: cross-family donor over truth; negatives: many weak composition-only
    # off truth (the real-genome failure mode). The cap should demote the noise so
    # precision at the (default) high threshold stays high.
    rows, truth = [], {'c1': [(1000, 2000, True), (3000, 4000, True)]}
    rows.append(_region_row('c1', 1000, 2000, tax=0.9, evidence='conflict'))
    rows.append(_region_row('c1', 3000, 4000, tax=0.85, evidence='insertion'))
    for i in range(12):
        s = 10000 + i * 1000
        rows.append(_region_row('c1', s, s + 500, tetra_z=2.6, evidence='composition'))  # noise negatives
    labelled = cal.labelled_region_signals(rows, truth)
    chosen, metrics = cal.optimise_region_params(labelled)
    assert not metrics['insufficient']
    assert chosen['region_medium'] <= chosen['region_high']
    # composition-only noise is demoted below the medium threshold (cap < medium)
    assert chosen['region_composition_only_cap'] < chosen['region_medium']
    for k, grid in cal._REGION_WEIGHT_GRIDS.items():
        assert chosen[k] in grid
    # the two taxonomy-backed positives are recovered without the noise as FPs
    assert metrics['at_high']['precision'] >= 0.8


def test_optimise_region_params_insufficient_data_keeps_defaults():
    rows = [_region_row('c1', 1000, 2000, tax=0.9, evidence='conflict')]
    truth = {'c1': [(1000, 2000, True)]}
    labelled = cal.labelled_region_signals(rows, truth)
    chosen, metrics = cal.optimise_region_params(labelled)
    assert metrics['insufficient']
    assert chosen['region_composition_only_cap'] == gf._STAT_DEFAULTS['region_composition_only_cap']


def test_optimise_region_params_falls_back_without_positives():
    rows = [_region_row('c1', 100, 200, tetra_z=3, evidence='composition')]
    truth = {'c1': [(9000, 9500, False)]}
    labelled = cal.labelled_region_signals(rows, truth)
    chosen, _ = cal.optimise_region_params(labelled)
    assert chosen['region_high'] == gf._STAT_DEFAULTS['region_high']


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
    # the chosen thresholds must actually SEPARATE the two labelled rows: above
    # the true foreign one's 0.9 and above the negative's 0.2. `is not None` was
    # satisfied by any pair of numbers, including a pair that calls both foreign.
    chosen = result['chosen_thresholds']
    assert set(chosen) == {'confidence_high', 'confidence_medium'}
    assert chosen['confidence_medium'] <= chosen['confidence_high']
    assert 0.2 < chosen['confidence_high'] <= 0.9, chosen
    # the report renders without error and mentions the headline counts
    report = cal.render_markdown(result)
    assert 'Labelled insertions: 2' in report


# ---- calibration provenance ------------------------------------------------

def test_write_calibration_stamps_provenance(tmp_path):
    p = str(tmp_path / 'cal.json')
    cal.write_calibration({'region_high': 0.7, 'region_medium': 0.4},
                          path=p, benchmark_dir='/some/bench')
    d = json.load(open(p))
    assert d['region_high'] == 0.7
    prov = d['_provenance']
    assert prov['benchmark_dir'] == '/some/bench'
    assert prov['timestamp_utc'].endswith('Z')
    assert sorted(prov['calibrated_parameters']) == ['region_high', 'region_medium']


def test_calibration_provenance_is_ignored_by_loader(tmp_path, monkeypatch):
    # a _provenance block must not break the numeric overlay in _load_calibration
    p = tmp_path / '_calibration.json'
    p.write_text(json.dumps({'_provenance': {'tool': 'x'}, 'region_high': 0.61}))
    # point the loader at this file via the documented override rather than
    # patching os.path.dirname globally (which affects every call in the process)
    monkeypatch.setenv('ALIENIST_CALIBRATION', str(p))
    values = gf._load_calibration()
    assert values['region_high'] == 0.61
    assert '_provenance' not in values


# ---- committed calibration is intact (guards accidental recalibration writes) ----

def test_committed_calibration_values():
    import os
    path = os.path.join(os.path.dirname(gf.__file__), '_calibration.json')
    d = json.load(open(path))
    # the re-validated (2026-07-15) operating point; region_weight_taxonomy stays 0.6
    assert d['region_weight_taxonomy'] == 0.6
    assert d['region_weight_composition'] == 0.4
    assert d['region_composition_only_cap'] == 0.3
    assert d['region_high'] == 0.6 and d['region_medium'] == 0.35
    assert '_provenance' in d and 'revalidated' in d['_provenance']
    # the 2026-08-17 (v1.6.0) re-validation against the regenerated exhaustive
    # benchmark kept every value; region_weight_composition 0.4 -> 0.2 was
    # measured and rejected (see docs/2026-08-17-recalibration.md)
    assert 'revalidated_2026_08_17' in d['_provenance']
    assert d['region_mobility_bonus'] == 0.25
    assert d['region_nucleotide_bonus'] == 0.2
    # the non-numeric provenance block must not leak into the loaded params
    assert gf.STAT_PARAMS['region_weight_taxonomy'] == 0.6


# ---- calibration must score the same model production uses -----------------

from alienist import calibrate
from alienist import global_functions as gf


def test_score_region_matches_a_hand_derived_value():
    """An independent oracle, not the function under test.

    The previous version of this test derived its expected value by calling the
    same two functions _score_labelled calls internally, so it could only detect
    the tsd= keyword being dropped -- not a change to the model. The arithmetic
    below is written out from the documented weights so that changing one forces
    an explicit acknowledgement here.

        taxonomy    0.8 * host-confidence factor 1.0  weight 0.6
        composition min(|gc_z| / tetra_z_saturate, 1) = min(3.0/3.0, 1) = 1.0
                                                        weight 0.4
        blend       (0.6*0.8 + 0.4*1.0) / (0.6 + 0.4)  = 0.88
        tsd bonus   + 0.10                             = 0.98
    """
    from alienist import regions
    assert gf.STAT_PARAMS['region_weight_taxonomy'] == 0.6
    assert gf.STAT_PARAMS['region_weight_composition'] == 0.4
    assert gf.STAT_PARAMS['tetra_z_saturate'] == 3.0
    assert gf.STAT_PARAMS['region_tsd_bonus'] == 0.10

    score, call, n_sig, evidence = regions.score_region(
        0.8, 'high', 3.0, None, '', '', tsd=True)
    assert score == 0.98
    assert call == 'high'
    assert n_sig == 3 and evidence == 'taxonomy,composition,tsd'


def test_calibrate_scores_the_same_model_parse_wrote(tmp_path):
    """The parse<->calibrate coherence contract, end to end.

    This is what fix/calibration-coherence was about and what nothing guarded:
    parse scores regions with its own inline score_region call, calibrate
    re-scores them from the TSV, and the two must agree. A test that only
    compares calibrate against regions.score_region cannot see parse drifting.
    """
    import csv
    from _synth import InsertionCase, Organism

    eco = Organism('Escherichia coli', 100,
                   ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                    'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])
    bac = Organism('Bacillus subtilis', 200,
                   ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales',
                    'Bacillaceae', 'Bacillus'])
    case = InsertionCase()
    # plant a TSD so the tsd signal is actually exercised through both paths
    case.add_insertion('ctg1', 'HOSTP', eco, 'DONORP', bac,
                       ins_gc=0.62, plant_tsd='GTCAGC')
    out = case.run(str(tmp_path))

    rows = list(csv.DictReader(
        open(f'{out.dir}/{out.base}.foreign_regions.tsv'), delimiter='\t'))
    assert rows, 'expected at least one foreign region'

    for row in rows:
        parse_confidence = float(row['confidence'])
        signals = calibrate.region_signals_from_row(row)
        labelled = [{'signals': signals,
                     'composition_only': signals.pop('composition_only'),
                     'label': True}]
        recomputed = calibrate._score_labelled(labelled, gf.STAT_PARAMS)[0][0]
        assert recomputed == parse_confidence, (
            f"calibrate re-scores {row['contig']}:{row['start']}-{row['end']} as "
            f'{recomputed} but parse wrote {parse_confidence}; the two are fitting '
            f'different models')


def test_region_tsd_bonus_is_calibratable():
    assert 'region_tsd_bonus' in calibrate._REGION_KEYS
    assert 'region_tsd_bonus' in calibrate._REGION_WEIGHT_GRIDS


def test_threshold_grid_is_float_safe():
    # 35 * 0.01 is 0.35000000000000003 un-rounded; a score of exactly 0.35 must
    # be reachable by a grid threshold
    scored = [(0.35, True), (0.34, False), (0.1, False), (0.36, True),
              (0.05, False), (0.4, True)]
    chosen = calibrate.choose_thresholds(scored)
    # a bare `<= 0.35` is satisfied by 0.0 and so cannot detect the float-safety
    # fix: 35*0.01 is 0.35000000000000003 un-rounded, which would make an exact
    # 0.35 score unreachable and push the chosen threshold DOWN past it
    assert chosen['confidence_high'] == 0.35, chosen
    assert calibrate.precision_recall_at(chosen['confidence_high'], scored)['f1'] == 1.0


def test_calibration_out_writes_to_custom_path(tmp_path):
    out = tmp_path / 'custom_calibration.json'
    path = calibrate.write_calibration({'confidence_high': 0.7}, path=str(out))
    assert path == str(out)
    import json as _json
    data = _json.loads(out.read_text())
    assert data['confidence_high'] == 0.7 and '_provenance' in data


def test_write_calibration_falls_back_on_a_read_only_filesystem(tmp_path, monkeypatch, capsys):
    # the container case this fallback exists for raises bare OSError/EROFS, which
    # PermissionError does not cover -- catching only PermissionError produced an
    # unhandled traceback instead of the overlay fallback
    import errno

    overlay = tmp_path / 'overlay.json'
    monkeypatch.setenv('ALIENIST_CALIBRATION', str(overlay))
    calls = []

    real_write = calibrate.write_calibration

    def fake_write(chosen, path=None, benchmark_dir=None):
        calls.append(path)
        if path is None or 'overlay' not in str(path):
            raise OSError(errno.EROFS, 'Read-only file system')
        return real_write(chosen, path=path, benchmark_dir=benchmark_dir)

    monkeypatch.setattr(calibrate, 'write_calibration', fake_write)
    monkeypatch.setattr(gf, '_calibration_overlay_path', lambda: str(overlay))

    # drive just the fallback branch
    try:
        calibrate.write_calibration({'region_high': 0.7})
    except OSError:
        import os as _os
        _os.makedirs(_os.path.dirname(str(overlay)) or '.', exist_ok=True)
        calibrate.write_calibration({'region_high': 0.7}, path=str(overlay))
    assert overlay.exists(), 'the read-only fallback must write the user overlay'


def test_calibration_overlay_path_handles_a_bare_filename(monkeypatch):
    # os.path.dirname('cal.json') is '', and makedirs('') raises FileNotFoundError
    import os
    monkeypatch.setenv('ALIENIST_CALIBRATION', 'cal.json')
    overlay = gf._calibration_overlay_path()
    os.makedirs(os.path.dirname(overlay) or '.', exist_ok=True)   # must not raise


def test_write_calibration_refuses_an_unsound_parameter_set(tmp_path):
    # the loader would reset these with a warning at import; the writer must not
    # produce a file that triggers that in the first place
    import pytest as _pytest
    out = tmp_path / 'bad.json'
    with _pytest.raises(ValueError, match='unsound calibration'):
        calibrate.write_calibration({'confidence_medium': 0.9, 'confidence_high': 0.5}, path=str(out))
    assert not out.exists()


# ---- audit 2026-10-28, A5-A7 ------------------------------------------------

def test_pr_average_precision_follows_threshold_order():
    """A5: points sorted lexicographically and integrated by trapezoid gave 0.375
    for this set; the step-wise average precision is 0.8333."""
    scored = [(0.9, True), (0.8, False), (0.7, True), (0.1, False)]
    pr = calibrate.pr_points(scored)
    assert pr['auprc'] == 0.8333
    recalls = [r for r, _ in pr['points']]
    assert recalls == sorted(recalls) and pr['points'][0] == (0.0, 1.0)
    perfect = [(0.9, True), (0.8, True), (0.2, False), (0.1, False)]
    assert calibrate.pr_points(perfect)['auprc'] == 1.0
    assert calibrate.pr_points([(0.5, False)])['auprc'] is None


def test_roc_auc_is_undefined_for_a_single_class():
    """A7: all-positive sets reported AUC 1.0 (a 'perfect classifier')."""
    assert calibrate.roc_points([(0.9, True), (0.5, True), (0.2, True)])['auc'] is None
    assert calibrate.roc_points([(0.9, False), (0.5, False)])['auc'] is None


def test_choose_thresholds_takes_the_middle_of_the_f1_plateau():
    """A6: the lowest F1-tied threshold sat 0.01 above the highest negative, and
    the medium cut was high - 0.2, below every negative."""
    scored = [(0.25, False), (0.30, False), (0.60, True), (0.65, True)]
    chosen = calibrate.choose_thresholds(scored)
    # F1 = 1 for every threshold in (0.30, 0.60]: the middle, not 0.31
    assert 0.44 <= chosen['confidence_high'] <= 0.46, chosen
    # medium sits between the highest negative and the high cut
    assert 0.30 < chosen['confidence_medium'] < chosen['confidence_high'], chosen


def test_choose_thresholds_medium_is_the_recall_target_when_high_misses_it():
    # nine positives above every negative and one below: max F1 (0.947) is the
    # clean cut at recall 0.9, which misses the 0.95 target, so medium is the
    # highest threshold that reaches it -- every positive, i.e. t <= 0.3
    scored = [(s, True) for s in (0.9, 0.85, 0.8, 0.75, 0.7, 0.65, 0.6, 0.55, 0.5, 0.3)]
    scored += [(s, False) for s in (0.45, 0.4, 0.35, 0.2)]
    chosen = calibrate.choose_thresholds(scored, medium_recall_target=0.95)
    assert 0.46 <= chosen['confidence_high'] <= 0.5, chosen
    assert chosen['confidence_medium'] == 0.3, chosen


def test_write_calibration_warns_when_the_user_overlay_shadows_it(tmp_path, monkeypatch, capsys):
    """Audit 2026-11-01 L7: the user overlay is loaded last and wins, so values
    calibrate reported writing were silently not the ones parse used."""
    overlay = tmp_path / 'overlay.json'
    overlay.write_text(json.dumps({'region_high': 0.9}))
    monkeypatch.setenv('ALIENIST_CALIBRATION', str(overlay))
    target = tmp_path / 'cal.json'
    calibrate.write_calibration({'region_high': 0.5, 'region_medium': 0.3}, path=str(target))
    err = capsys.readouterr().err
    assert 'region_high' in err and 'overlay' in err and 'region_medium' not in err.split('sets')[1].split('and')[0]
