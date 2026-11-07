"""Prophage benchmark for classify's MIN_VIRAL_F_MATCH (docs/usage.md).

usage: bench.py <genome.fna> <accession> <organism> <prophage_coordinates.tsv> <viral_db> <out.tsv>

Per genome in genomes.tsv: the RefSeq FASTA and GenBank files (NCBI datasets), PhiSpy
5.0.10 run on the GenBank file, and the NCBI-viruses 2025.01 k=31 sourmash database
(absolute path). analyze.py summarises the outputs. Not run in CI.

Region sets per genome:
  flagged  - anomalous composition windows, merged as classify does (gap 5000, >= 2000 bp)
  random5, random20 - random windows with no PhiSpy prophage within 10 kb
  tile10   - 10 kb tiles across each provirus (the prophage held in part)
  whole    - each provirus whole
Label: pos when >= 50% of the region lies in a provirus, neg when none of it
(and, for random windows, none within 10 kb), amb otherwise.
"""
import csv
import random
import sys
import zlib

from Bio import SeqIO

from alienist import classify, global_functions

fna, acc, organism, gsum, db, out = sys.argv[1:7]
seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(fna, 'fasta')}
host = classify.taxon_genus(organism)
host_tokens = {host} if host else set()

# PhiSpy prophage_coordinates.tsv: pp, contig, start, stop, ... (no header)
prov = {}
with open(gsum) as fo:
    for line in fo:
        f = line.rstrip('\n').split('\t')
        if len(f) < 4 or f[1] not in seqs:
            continue
        s, e = sorted((int(f[2]), int(f[3])))
        prov.setdefault(f[1], []).append((s, e, 0.0))


def overlap(ctg, s, e, margin=0):
    return sum(max(0, min(e, pe + margin) - max(s, ps - margin) + 1) for ps, pe, _ in prov.get(ctg, []))


def label(ctg, s, e):
    ov = overlap(ctg, s, e)
    if ov >= 0.5 * (e - s + 1):
        return 'pos'
    return 'neg' if ov == 0 else 'amb'


regions = {}   # (ctg, s, e) -> set of region-set names


def add(ctg, s, e, kind):
    regions.setdefault((ctg, s, e), set()).add(kind)


# flagged: composition scan with parse's defaults, FDR over the whole genome
per = []
pooled = []
for ctg, seq in seqs.items():
    res = global_functions.composition_anomalies(seq)
    per.append((ctg, res['windows']))
    pooled.extend(res['windows'])
testable = [w for w in pooled if w.get('reason') != 'too_many_n']
global_functions.fdr_label_windows(testable)
anom = []
for ctg, wins in per:
    for w in wins:
        if w.get('anomalous') and w.get('reason') != 'too_many_n':
            anom.append((ctg, int(w['start']), int(w['end']), 'comp'))
for ctg, s, e, _src in classify.merge_regions(anom, gap=5000):
    if e - s + 1 >= 2000:
        add(ctg, s, e, 'flagged')

rng = random.Random(zlib.crc32(acc.encode()))   # hash() varies per process
for length, kind, n in ((5000, 'random5', 40), (20000, 'random20', 20)):
    contigs = [c for c in seqs if len(seqs[c]) > length * 3]
    weights = [len(seqs[c]) for c in contigs]
    got, tries = 0, 0
    while got < n and tries < 5000:
        tries += 1
        ctg = rng.choices(contigs, weights)[0]
        s = rng.randint(1, len(seqs[ctg]) - length)
        e = s + length - 1
        if overlap(ctg, s, e, margin=10000) == 0:
            add(ctg, s, e, kind)
            got += 1

for ctg, ps in prov.items():
    for s0, e0, _score in ps:
        add(ctg, s0, e0, 'whole')
        s = s0
        while s + 2000 <= e0:
            add(ctg, s, min(s + 9999, e0), 'tile10')
            s += 10000

roi = [(c, s, e, ','.join(sorted(k))) for (c, s, e), k in regions.items()]
results = classify.classify_regions(roi, seqs, [db], ksize=31, scaled=50, min_len=0)

cols = ['acc', 'host', 'set', 'contig', 'start', 'end', 'length', 'label', 'prov_overlap',
        'taxon', 'f_match', 'match_bp', 'f_query', 'implied_ref_bp', 'viral', 'name_genus',
        'viral_name_alone', 'reason']
with open(out, 'w') as fo:
    w = csv.writer(fo, delimiter='\t')
    w.writerow(cols)
    for r in results:
        key = (r['contig'], int(r['start']), int(r['end']))
        m = (r.get('matches') or [{}])[0]
        taxon = r.get('assigned_taxon', '')
        fm = float(r['f_match']) if r.get('f_match') not in ('', None) else ''
        bp = r.get('match_bp', '')
        implied = round(bp / fm) if taxon and fm else ''
        viral = classify.is_viral_name(taxon) if taxon else ''
        genus = classify.taxon_genus(taxon) if taxon else None
        # foreign by the viral word only: the name gives the host genus or none
        alone = (bool(viral) and (not host_tokens or genus is None or genus in host_tokens)
                 if taxon else '')
        for kind in sorted(regions[key]):
            w.writerow([acc, host, kind, key[0], key[1], key[2], key[2] - key[1] + 1,
                        label(*key), overlap(*key), taxon, fm, bp, m.get('f_query', ''),
                        implied, viral, classify.taxon_genus(taxon) if taxon else '',
                        alone, r.get('reason', '')])
print(acc, host, 'regions', len(roi), 'proviruses', sum(len(v) for v in prov.values()))
