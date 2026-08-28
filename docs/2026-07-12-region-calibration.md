# Foreign-region caller: calibration against a real benchmark
> Note: the shipped calibration caps composition-only regions at **0.3**; the
> 0.55 appearing below is the pre-calibration code default. See
> `docs/2026-08-17-recalibration.md` for the current operating point.


**Date:** 2026-07-12
**Status:** Calibrated (`alienist/_calibration.json` committed)

## Context

The unified foreign-region caller (`alienist/regions.py`) scores each candidate region
from a fused blend of taxonomy, composition, mobility and nucleotide signals, and turns
the score into a high/medium/low call with thresholds in
`global_functions._STAT_DEFAULTS`. Those thresholds — and the composition-only cap added
to curb over-calling — were set by judgement. This document calibrates them against a
labelled benchmark of real genomes plus engineered controls, using the region-mode
extension of `alienist calibrate`.

## Benchmark

Five scenario-spanning cases (assembled reproducibly by
`tests/eval/build_region_benchmark.py`; genomes/DB are large and not committed):

| Case | Genome | Scenario | Truth |
|---|---|---|---|
| `salmonella_lt2` | *S.* Typhimurium LT2 (NC_003197.2) | multi-gene pathogenicity islands | 11 IslandPick GIs |
| `ecoli_mg1655` | *E. coli* K-12 MG1655 (NC_000913.3) | cryptic prophage | 4 IslandPick GIs |
| `ecoli_sakai` | *E. coli* O157:H7 Sakai (NC_002695.2) | O-islands / prophage | 41 IslandPick GIs |
| `francisella_engineered` | shipped `example_data` | engineered AMR + recombined island | AMPC + Bacillus Cry (documented) |
| `crispr_cas9_knockin` | *E. coli* MG1655 slice + *S. pyogenes* Cas9 | modern CRISPR/Cas9 edit | exact (planted Q99ZW2 CDS) |

**Truth provenance.** Genomic-island positives are the **IslandPick** curated reference
set from IslandViewer 4 (comparative genomics;
https://www.pathogenomics.sfu.ca/islandviewer/download/). IslandPick is
**high-precision / low-recall**: it only calls islands with sequenced relatives, so a
real but uncatalogued island is scored as a *false positive* (benchmark incompleteness).
The engineered *Francisella* and CRISPR cases carry exact truth. Each genome was aligned
`align --tile 50000 --sensitivity mid-sensitive --max_target_seqs 25` and parsed with
`--query --composition_scan`.

## Method

`alienist calibrate` now tunes the region caller as well as insertion confidence. Because
`.foreign_regions.tsv` carries every input signal per region, any candidate weight vector
is re-scored by calling `regions.score_region(params=…)`, so weights, thresholds and the
composition-only cap are all fitted from the same persisted outputs (no re-parsing):
coordinate-ascent over the four region weights, then fit the composition-only cap on the
composition-only subset, then (would) choose the call thresholds. A guard keeps a
parameter at its default unless ≥12 labelled regions with ≥2 of each class support a move.

## Results

301 regions were labelled across the five cases (42 overlapping a foreign truth locus).
The composition-only subset dominates and is low-precision:

| subset | n | foreign | precision |
|---|---|---|---|
| composition-only (no taxonomy/mobility) | 273 | 33 | **0.12** |
| taxonomy-backed (insertion / conflict) | 28 | 9 | 0.32 |

Calling composition-only anomalies "foreign" at the default cap (0.55, i.e. reachable as
*medium*) is the over-calling problem, quantified:

| configuration | tp | fp | precision | recall |
|---|---|---|---|---|
| default cap 0.55 (composition-only can be medium) | 41 | **245** | 0.14 | 0.98 |
| calibrated cap 0.30 (composition-only → low) | 8 | **5** | **0.62** | 0.19 |

Demoting composition-only regions to *low* cuts false positives from 245 to 5 and lifts
precision from 0.14 to 0.62. The taxonomy/protein-corroborated detections are unaffected —
on the canonical (exhaustive) *Francisella* run the three genuine events remain the top
high calls (Bacillus Cry island 0.91, Bacillus fragment 0.86, AMPC insertion 0.66), and
the CRISPR Cas9 knock-in is called high (donor *Streptococcaceae* in an *E. coli* host).

The recall drop (0.98 → 0.19) is honest, not a regression: most catalogued GIs are
non-coding / phage and are only seen by the composition scan, whose standalone precision
is ~12 %. They are still **surfaced** (written to `.foreign_regions.tsv` and
`.composition.tsv`, and passed to the nucleotide `classify` layer) — they are no longer
asserted as confident foreign calls without corroboration. A composition anomaly that
*also* carries a mobility gene (the IslandPath-DIMOB rule) keeps its bonus and can still
reach medium/high.

## Chosen parameters (`alienist/_calibration.json`)

```
region_composition_only_cap: 0.55 -> 0.30   # the robust, decision-relevant change
region_mobility_bonus:       0.15 -> 0.25   # minor; weakly constrained here
region_weight_taxonomy/composition, region_high (0.60), region_medium (0.35): unchanged
```

Insertion `confidence_*` thresholds were **not** written: the benchmark's islands are not
protein insertions, so there was insufficient labelled insertion data (a single labelled
insertion collapses the max-F1 threshold to 0.0 — now guarded against).

## Limitations

- **Truth incompleteness.** IslandPick is high-precision / low-recall, so the reported
  precision is a *lower bound* (some "false positives" are real, uncatalogued islands) and
  the global call thresholds (`region_high`, `region_medium`) are **not** robustly
  identified — once the cap removes the composition noise, almost any threshold separates
  the remainder. They are therefore kept at their defaults; only the composition-only cap
  (robust regardless of GI-catalogue completeness) and a minor mobility nudge are moved.
- **Alignment sensitivity.** The benchmark used a fast tiled alignment
  (`--max_target_seqs 25`); it downgrades some true conflicts (e.g. the Bacillus Cry
  island in the tiled *Francisella* run) to composition-only. An exhaustive alignment
  recovers them as taxonomy-backed high calls. The cap calibration is unaffected (a
  composition-only region is low-precision either way), but recall depends on alignment
  depth.
- These values are re-derivable and tunable: rebuild the benchmark with
  `tests/eval/build_region_benchmark.py` and re-run
  `alienist calibrate --benchmark_dir … --write_calibration`.
