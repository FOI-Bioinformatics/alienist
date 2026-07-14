"""Unit tests for the standalone sliding-window compositional anomaly scan.

Builds a contig with a uniform GC background and a single GC-divergent island and
checks that the scan flags windows over the island and not the background. The
anomalous decision is FDR-based (Benjamini-Hochberg q-values over the pooled
windows). No DIAMOND, no network; fully deterministic.
"""

from alienist import global_functions as gf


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


# ---- Track A: SigHunt/Alien_hunter-inspired options -------------------------

import random


def _block(n, gc, seed):
    rng = random.Random(seed)
    return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))


def test_default_is_unchanged_contig_background():
    # the new options must not change the default (whole-contig) behaviour
    a = gf.composition_anomalies(SEQ, window=5000, step=2500)
    b = gf.composition_anomalies(SEQ, window=5000, step=2500, background='contig')
    assert [w['score'] for w in a['windows']] == [w['score'] for w in b['windows']]


def test_local_background_sharpens_a_local_island():
    # bimodal genome: 40% then 70% GC; a 40% island in the 70% half is a clear LOCAL
    # outlier but blends with the other half globally. Local background scores it higher.
    left = _block(100000, 0.40, 1)
    right = _block(100000, 0.70, 2)
    island = _block(6000, 0.40, 3)
    genome = left + right[:50000] + island + right[50000:]
    isl = lambda res: [w for w in res['windows'] if not (w['end'] < 150001 or w['start'] > 156000)]
    contig = gf.composition_anomalies(genome, local_span=30000, background='contig')
    local = gf.composition_anomalies(genome, local_span=30000, background='local')
    assert max(w['score'] for w in isl(local)) > max(w['score'] for w in isl(contig))


def test_dias_score_grades_and_accumulates():
    assert gf._dias_score(0.5) == 0
    assert gf._dias_score(1.5) == 1
    assert gf._dias_score(2.5) == 2
    assert gf._dias_score(3.5) == 3
    assert gf._dias_score(-3.5) == -3
    # the scan accepts score='dias' and yields integer-band scores
    res = gf.composition_anomalies(SEQ, window=5000, step=2500, score='dias')
    assert all(float(w['score']).is_integer() for w in res['windows'])


def test_informative_kmer_weights_mean_about_one():
    profiles = [gf._kmer_frequencies(_block(5000, 0.5, s), 4) for s in range(8)]
    w = gf._informative_kmers([p for p in profiles if p])
    assert w and abs(sum(w.values()) / len(w) - 1.0) < 1e-6

# ---- N-rich (assembly-gap) window guard ------------------------------------

def test_n_rich_window_is_not_flagged():
    # background + a 5 kb run of Ns (a scaffold gap) + more background.
    # The all-N window has gc=0.0, which without a guard produces a large negative
    # gc_z and a spurious anomaly; it must instead be excluded.
    seq = (BG * (20000 // 5)) + ('N' * 5000) + (BG * (20000 // 5))
    res = _scan(seq, window=5000, step=2500)
    assert res['reason'] == 'ok'
    n_windows = [w for w in res['windows'] if w['n_frac'] > 0.5]
    assert n_windows, 'expected at least one N-dominated window'
    for w in n_windows:
        assert w['reason'] == 'too_many_n'
        assert not w['anomalous']
        assert w['gc_z'] == 0.0 and w['p_value'] == 1.0
    # a pure-background window keeps a low N-fraction and is testable
    bg = [w for w in res['windows'] if w['n_frac'] == 0.0]
    assert bg and all('reason' not in w or w['reason'] != 'too_many_n' for w in bg)
