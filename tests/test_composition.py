"""Unit tests for the standalone sliding-window compositional anomaly scan.

Builds a contig with a uniform GC background and a single GC-divergent island and
checks that the scan flags windows over the island and not the background. The
anomalous decision is FDR-based (Benjamini-Hochberg q-values over the pooled
windows). No DIAMOND, no network; fully deterministic.
"""

from propol import global_functions as gf


# 22 kb background (GC 0.4) + 6 kb island (GC 0.8) + 22 kb background = 50 kb
BG = 'AATGC'      # GC 2/5 = 0.40
ISLAND = 'GGCGC'  # GC 4/5 = 0.80
ISLAND_START = 22001
ISLAND_END = 28000
SEQ = (BG * (22000 // 5)) + (ISLAND * (6000 // 5)) + (BG * (22000 // 5))


def _scan(seq, **kw):
    """Run the per-contig scan and apply the genome-wide FDR labelling."""
    res = gf.composition_anomalies(seq, **kw)
    gf.fdr_label_windows(res['windows'])
    return res


def test_island_is_flagged():
    res = _scan(SEQ, window=5000, step=2500)
    assert res['reason'] == 'ok'
    windows = res['windows']
    assert windows, 'expected windows for a 50 kb contig'
    anomalous = [w for w in windows if w['anomalous']]
    assert anomalous, 'expected at least one anomalous window'
    # every flagged window should overlap the GC island
    for w in anomalous:
        assert not (w['end'] < ISLAND_START or w['start'] > ISLAND_END), \
            f'flagged window {w["start"]}-{w["end"]} does not overlap the island'


def test_background_is_not_flagged():
    res = _scan(SEQ, window=5000, step=2500)
    windows = res['windows']
    # a window entirely in the left background must not be flagged
    bg = [w for w in windows if w['end'] < ISLAND_START]
    assert bg, 'expected background windows'
    assert all(not w['anomalous'] for w in bg)
    # the island raises GC, so its windows have a clearly positive GC z-score
    island = [w for w in windows if not (w['end'] < ISLAND_START or w['start'] > ISLAND_END)]
    assert max(w['gc_z'] for w in island) > 2.5


def test_windows_carry_pvalue_and_qvalue():
    res = _scan(SEQ, window=5000, step=2500)
    for w in res['windows']:
        assert 0.0 <= w['p_value'] <= 1.0
        assert 0.0 <= w['q_value'] <= 1.0


def test_short_contig_is_untestable():
    res = gf.composition_anomalies('ACGT' * 100, window=5000)
    assert res['reason'] == 'too_short' and res['windows'] == []
    # too few windows to estimate a background
    res2 = gf.composition_anomalies(BG * 2000, window=5000, step=2500, min_windows=99)
    assert res2['reason'] == 'too_few_windows' and res2['windows'] == []
