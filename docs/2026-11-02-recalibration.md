# Re-calibration against the 1.10.0 benchmark (2026-11-02)

Decision: **no calibrated parameter changed.** The F1-max search proposed
`region_weight_taxonomy` 0.6 -> 0.8 and `region_weight_composition` 0.4 -> 0.2, the
same direction as in 2026-07-15 and 2026-08-17, and again it is slightly worse at the
thresholds the caller uses. 1.10.0 itself barely moves this benchmark: on the same
alignments, 1.9.0 and 1.10.0 produce identical region-level labelled data.

## What was run

The benchmark was rebuilt from scratch with `tests/eval/build_region_benchmark.py`
(five cases: IslandPick reference genomic islands for *Salmonella* LT2, *E. coli*
MG1655 and O157:H7 Sakai; the engineered *Francisella* example; the Cas9 knock-in),
59 truth loci in all. Building it exposed two defects in the builder, fixed alongside
this record: it read a macOS AppleDouble file (`._all_gis_islandpick_iv4.csv`) from
the IslandPick archive instead of the CSV, and it downloaded that archive with
certificate checking disabled (`curl -k`).

| Step | Setting |
| --- | --- |
| Database | Swiss-Prot, release of 2026-09-03 (`alienist download swissprot --build`, 575,748 entries) |
| Alignment | `align --tile 50000 --sensitivity mid-sensitive --max_target_seqs 0` (as in 2026-08-17) |
| Parse | `parse --query`, composition scan on (the default); no taxdump |
| Code | 1.9.0 (`v1.9.0`) and 1.10.0 (`main` at `c13382c`), on the **same** alignments |

Labelled regions: **948, 140 true foreign** (2026-08-17: 530 / 81). The two runs are
not a controlled comparison: the Swiss-Prot release and three code releases differ.

## The proposal, and why it was not adopted

Measured over all 948 labelled regions of the 1.10.0 outputs:

| | at `high` (0.6) | at `medium` (0.35) | best F1 over grid | ROC AUC |
| --- | --- | --- | --- | --- |
| committed (taxonomy 0.6, composition 0.4) | P 0.6923 / R 0.1929 / **F1 0.3017** (tp 27, fp 12) | P 0.3742 / R 0.4357 / **F1 0.4026** (tp 61, fp 102) | 0.4026 | 0.6547 |
| proposed (0.8 / 0.2) | P 0.7027 / R 0.1857 / F1 0.2938 (tp 26, fp 11) | P 0.3806 / R 0.4214 / F1 0.4000 (tp 59, fp 96) | 0.4000 | 0.6567 |

1. **It is worse at both thresholds the caller uses.** It trades one true positive for
   one false positive at `high` and two true positives for six false positives at
   `medium`, lowering F1 at both.
2. **Its only gain is not decision-relevant:** ROC AUC rises by 0.002, a ranking
   measure over thresholds no call uses, while best F1 falls.
3. **It would halve the composition signal,** the evidence that carries non-coding
   foreign DNA, which this high-precision / low-recall genomic-island reference
   under-represents (the reason given in both earlier decisions).

The 1.9.0 outputs give the same table to the last digit, so the decision does not
depend on the 1.10.0 changes.

Insertion thresholds stay at their documented defaults: the benchmark labels 88
insertions but only **one** true foreign (the AmpC insert), below the two the write
guard requires before moving `confidence_high` / `confidence_medium`. The suggested
values (0.69 / 0.663) rest on that single positive.

`gc_min_host_length` (new in 1.10.0, 400 bp) is not exercised here: every case is a
complete genome or a 200 kb slice, so no insert lacks host sequence. It keeps the
value chosen by measurement (a native 2 kb insert reads |GC deviation| >= 0.10
against 400 bp of host 0.03 % of the time).

## What 1.10.0 changed on this benchmark

On identical alignments, 1.9.0 -> 1.10.0:

| Case | Changed |
| --- | --- |
| crispr_cas9_knockin, ecoli_mg1655, ecoli_sakai | nothing (every output byte-identical) |
| francisella_engineered | the AmpC insert's `host_gc` 0.3317 -> 0.3175 and `gc_deviation` 0.2527 -> 0.2669 (the host now excludes the insert), `tetra_zscore` 12.05 -> 11.8 (saturated either way); one within-family HSLU insert 0.3996 -> 0.4000 (`low` -> `medium`, still `native`, no region); the AmpC region's `tetra_z` 12.05 -> 11.8, its score unchanged (0.6572, high) |
| salmonella_lt2 | two XYLG inserts' `tetra_zscore` 3.273 -> 3.28 (excised host) |

Every `evaluate` metric is identical between the two versions. Per case (1.10.0):

| Case | Regions (called) | Foreign regions P / R / F1 | Truth loci recovered |
| --- | --- | --- | --- |
| crispr_cas9_knockin | 6 (2) | 0.5 / 1.0 / 0.667 | 1 of 1 |
| francisella_engineered | 74 (4) | 0.667 / 1.0 / 0.8 | 2 of 2 |
| ecoli_sakai | 423 (110) | 0.518 / 0.740 / 0.610 | 21 of 41 |
| salmonella_lt2 | 286 (25) | 0.04 / 0.091 / 0.056 | 1 of 11 |
| ecoli_mg1655 | 220 (23) | 0.0 / 0.0 / 0.0 | 0 of 4 |

*Salmonella* LT2 and MG1655 remain the weak cases, as in every earlier run: their
IslandPick loci are mostly composition-only, the regime the composition-only cap
holds below a confident call.

## Observed while running it

`parse` on one complete bacterial genome is slow and memory-hungry. A single 4.6 to
5.5 Mb contig with about 500,000 hits took 24 to 48 minutes and about 4.7 GB of
memory per run, in both versions; `--threads` cannot help, since the work is
parallelised per contig and there is one. Three such parses at once exceeded the
container's memory limit. Worth profiling before the next large benchmark.
