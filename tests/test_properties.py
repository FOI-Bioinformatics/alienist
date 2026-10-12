"""Property-based tests for the pure statistics in alienist.global_functions.

The example-based tests pin specific values; these pin the invariants that must
hold for any input (bounds, monotonicity, degenerate inputs), which is where the
audit found the guards were missing (division by zero on an all-zero weight set,
a crash on a non-positive step).
"""

import math

import pytest

hypothesis = pytest.importorskip('hypothesis')
from hypothesis import given, settings, strategies as st  # noqa: E402

from alienist import global_functions as gf  # noqa: E402

settings.register_profile('ci', max_examples=200, deadline=None)
settings.load_profile('ci')

_prob = st.floats(min_value=0.0, max_value=1.0, allow_nan=False)
_finite = st.floats(min_value=-1e6, max_value=1e6, allow_nan=False, allow_infinity=False)
_dna = st.text(alphabet='ACGTN', min_size=0, max_size=400)
_dna_lower = st.text(alphabet='ACGTNacgtn', min_size=0, max_size=400)


@given(st.lists(_prob, min_size=0, max_size=60))
def test_benjamini_hochberg_is_bounded_monotone_and_never_below_p(ps):
    qs = gf.benjamini_hochberg(ps)
    assert len(qs) == len(ps)
    for p, q in zip(ps, qs):
        assert 0.0 <= q <= 1.0
        assert q >= p - 1e-12, 'a q-value can never be smaller than its p-value'
    # q is monotone in p: a larger p never gets a smaller q
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    for a, b in zip(order, order[1:]):
        assert qs[a] <= qs[b] + 1e-12


@given(st.lists(_finite, min_size=0, max_size=40))
def test_robust_z_is_finite_and_zero_on_constant_input(values):
    zs = gf._robust_z(values)
    assert len(zs) == len(values)
    assert all(math.isfinite(z) for z in zs)
    if len(set(values)) <= 1:
        assert all(z == 0.0 for z in zs)


@given(st.lists(_finite, min_size=1, max_size=40))
def test_robust_location_scale_is_finite_and_non_negative(values):
    loc, scale = gf._robust_location_scale(values)
    assert math.isfinite(loc) and math.isfinite(scale) and scale >= 0
    if len(set(values)) == 1:
        assert scale == 0 and loc == values[0]


@given(st.one_of(st.none(), st.floats(0, 100)), st.one_of(st.none(), _prob),
       st.one_of(st.none(), st.floats(-1, 1)), st.one_of(st.none(), st.floats(-50, 50)),
       st.one_of(st.none(), _prob))
def test_insertion_confidence_is_bounded_and_labels_follow_thresholds(ident, cov, gc, tz, tax):
    score, label, n, evidence = gf.insertion_confidence(ident, cov, gc, tz, tax)
    assert 0.0 <= score <= 1.0
    assert label in ('high', 'medium', 'low')
    present = {'taxonomy': tax is not None,
               'composition': gc is not None or tz is not None,
               'quality': ident is not None}
    assert n == sum(present.values())
    assert set(evidence.split(',')) - {''} == {k for k, v in present.items() if v}
    P = gf.STAT_PARAMS
    if n == 0:
        assert (score, label) == (0.0, 'low')
    elif score >= P['confidence_high']:
        assert label == 'high'
    elif score >= P['confidence_medium']:
        assert label == 'medium'
    else:
        assert label == 'low'


@given(_dna_lower)
def test_gc_content_is_a_fraction_and_case_insensitive(seq):
    g = gf.gc_content(seq)
    assert 0.0 <= g <= 1.0
    assert g == gf.gc_content(seq.upper()) == gf.gc_content(seq.lower())
    if not any(c in 'ACGTacgt' for c in seq):
        assert g == 0.0


@given(st.lists(st.tuples(st.integers(0, 5000), st.integers(0, 5000)), min_size=0, max_size=30))
def test_union_bp_never_exceeds_the_sum_and_covers_every_range(ranges):
    total = gf.union_bp(ranges)
    normalised = [(min(a, b), max(a, b)) for a, b in ranges]
    assert total <= sum(e - s + 1 for s, e in normalised)
    assert all(total >= e - s + 1 for s, e in normalised) if ranges else total == 0
    # independent of order and of duplicates
    assert gf.union_bp(list(reversed(ranges))) == total
    assert gf.union_bp(ranges + ranges) == total


@given(st.lists(st.tuples(st.integers(0, 2000), st.integers(0, 200)), min_size=0, max_size=25),
       st.integers(-10, 2300), st.integers(0, 300))
def test_overlaps_any_agrees_with_the_linear_scan(raw, start, length):
    # build a merged, sorted, non-overlapping interval list as the callers do
    spans = sorted((s, s + ln) for s, ln in raw)
    merged = []
    for s, e in spans:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    end = start + length
    expected = any(s <= end and e >= start for s, e in merged)
    assert gf.overlaps_any(merged, start, end) == expected


@given(st.text(alphabet='ACGT', min_size=0, max_size=3000), st.integers(1, 500), st.integers(1, 500))
def test_composition_anomalies_never_raises_on_positive_window_and_step(seq, window, step):
    res = gf.composition_anomalies(seq, window=window, step=step, min_windows=2)
    assert 'windows' in res
    for w in res['windows']:
        assert 1 <= w['start'] <= w['end'] <= len(seq)   # 1-based, inclusive
        if 'q_value' in w and w['q_value'] is not None:
            assert 0.0 <= w['q_value'] <= 1.0
