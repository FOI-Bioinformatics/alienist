"""usage: analyze.py <dir of bench.py outputs>

Summarise the bench.py outputs: how well f_match and the implied reference size
separate prophage regions (pos) from non-prophage regions (neg) among viral best
matches that share >= 3000 bp (below that the relation is 'weak' already)."""
import csv
import glob
import random
import sys
from collections import Counter, defaultdict

MIN_BP = 3000
rows = []
for p in sorted(glob.glob(sys.argv[1] + '/*.tsv')):
    with open(p) as fo:
        rows.extend(csv.DictReader(fo, delimiter='\t'))
print('genomes', len({r['acc'] for r in rows}), 'rows', len(rows))
print('\nregions by set and label (classified = any best match; >=3kb = match_bp >= 3000)')
tab = Counter((r['set'], r['label']) for r in rows)
cls = Counter((r['set'], r['label']) for r in rows if r['taxon'])
big = Counter((r['set'], r['label']) for r in rows if r['taxon'] and int(r['match_bp'] or 0) >= MIN_BP)
for k in sorted(tab):
    print(f'  {k[0]:9s} {k[1]:4s} n={tab[k]:4d} classified={cls[k]:4d} >=3kb={big[k]:4d}')


def cand(r):
    return r['taxon'] and r['label'] in ('pos', 'neg') and int(r['match_bp'] or 0) >= MIN_BP


def dedup(rs):
    """one row per region (a region can be in several sets)"""
    seen, out = set(), []
    for r in rs:
        k = (r['acc'], r['contig'], r['start'], r['end'])
        if k not in seen:
            seen.add(k)
            out.append(r)
    return out


def sweep(rs, title):
    rs = dedup(rs)
    pos = [r for r in rs if r['label'] == 'pos']
    neg = [r for r in rs if r['label'] == 'neg']
    print(f'\n== {title}: pos {len(pos)} (genomes {len({r["acc"] for r in pos})}), '
          f'neg {len(neg)} (genomes {len({r["acc"] for r in neg})})')
    if not pos or not neg:
        return
    print('  f_match >= t       TPR    FPR   (neg kept)')
    for t in (0, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5):
        tp = sum(float(r['f_match']) >= t for r in pos)
        fp = sum(float(r['f_match']) >= t for r in neg)
        print(f'  {t:<6}           {tp/len(pos):.2f}   {fp/len(neg):.2f}   ({fp})')
    print('  implied ref <= T   TPR    FPR')
    for T in (100e3, 150e3, 200e3, 300e3, 500e3, 1e6):
        tp = sum(float(r['implied_ref_bp']) <= T for r in pos)
        fp = sum(float(r['implied_ref_bp']) <= T for r in neg)
        print(f'  {int(T/1000):>4} kb           {tp/len(pos):.2f}   {fp/len(neg):.2f}   ({fp})')
    print('  neg matches:', Counter(r['taxon'].split(' ', 1)[1][:40] for r in neg).most_common(8))
    print('  pos f_match quantiles:', quant([float(r['f_match']) for r in pos]))
    print('  neg f_match quantiles:', quant([float(r['f_match']) for r in neg]))
    print('  pos implied kb quantiles:', quant([float(r['implied_ref_bp']) / 1000 for r in pos]))
    print('  neg implied kb quantiles:', quant([float(r['implied_ref_bp']) / 1000 for r in neg]))


def quant(xs):
    xs = sorted(xs)
    return [round(xs[int(q * (len(xs) - 1))], 3) for q in (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)]


allv = [r for r in rows if cand(r)]
alone = [r for r in allv if r['viral_name_alone'] == 'True']
other = [r for r in allv if r['viral_name_alone'] == 'False']
sweep([r for r in alone if r['set'] in ('flagged',)], 'flagged regions, viral name alone')
sweep([r for r in allv if r['set'] in ('flagged',)], 'flagged regions, all viral best matches')
sweep([r for r in alone if r['set'] in ('tile10', 'random5', 'random20')], 'tiles vs random windows, viral name alone')
sweep([r for r in allv if r['set'] in ('tile10', 'random5', 'random20')], 'tiles vs random windows, all viral')
sweep([r for r in other if r['set'] in ('tile10', 'random5', 'random20', 'flagged')], 'other-genus viral names, all sets')

# genome bootstrap for the current rule (alone, f_match >= 0.1) on tiles+flagged vs random+flagged
pool = dedup([r for r in alone if r['set'] in ('tile10', 'flagged', 'random5', 'random20')])
by_g = defaultdict(list)
for r in pool:
    by_g[r['acc']].append(r)
gs = sorted(by_g)
rng = random.Random(1)
for t in (0.05, 0.1, 0.2):
    tprs, fprs = [], []
    for _ in range(1000):
        sample = [r for g in rng.choices(gs, k=len(gs)) for r in by_g[g]]
        p = [r for r in sample if r['label'] == 'pos']
        n = [r for r in sample if r['label'] == 'neg']
        if p and n:
            tprs.append(sum(float(r['f_match']) >= t for r in p) / len(p))
            fprs.append(sum(float(r['f_match']) >= t for r in n) / len(n))
    tprs.sort(); fprs.sort()
    ci = lambda xs: (round(xs[int(0.025 * len(xs))], 2), round(xs[int(0.975 * len(xs))], 2))
    print(f'\nbootstrap by genome, viral name alone, f_match >= {t}: TPR 95% {ci(tprs)}, FPR 95% {ci(fprs)}')
