# Re-calibration against the v1.6.0 benchmark (2026-08-17)

Decision: **no calibrated parameter changed.** The one proposal from the F1-max
search (`region_weight_composition` 0.4 -> 0.2) was rejected. This note records
what was re-run, what the benchmark regeneration itself uncovered, and why the
committed operating point was kept.

## What was re-run

The audit remediation for v1.6.0 changed insertion coordinates, insertion/deletion
size classification, alignment de-duplication and the composition FDR gate, so the
calibration benchmark had to be regenerated before any parameter could be re-fitted.

While regenerating it, the benchmark's own alignment settings turned out to be
compromised by the same defect the audit had identified in `screen`.

### The benchmark alignments were starved of the true donors

`run_bench.sh` aligned with `--max_target_seqs 25`. DIAMOND applies that cap **per
query sequence**, which under tiling means per tile. On the engineered Francisella
case the tile holding the insertion sits inside a SecA gene, and the SecA ortholog
family alone filled the cap: contig `NZ_JACVMB010000018.1` carried exactly 25
distinct subjects, all SecA homologues, and the alignment contained **zero** AmpC
hits. The documented donor was never aligned, so the insertion caller could only
choose among orthologues of the host gene itself.

That produced a plausible-looking but wrong result in the old benchmark:

| | old benchmark (capped) | v1.6.0 (exhaustive) | truth |
| --- | --- | --- | --- |
| donor | `SECA_ALIFM` (an *Aliivibrio* SecA) | `AMPC_ECOLI` | AmpC *E. coli* |
| coordinates | 14631-18467 (3836 bp) | 16131-17261 (1131 bp) | 16129-17259 |
| boundary Jaccard | 0.2948 | 0.9965 | - |
| call | medium (0.6185) | high (0.7425) | - |

The old entry only counted as a detection because its inflated span happened to
overlap the true locus. `run_bench.sh` now aligns exhaustively
(`--max_target_seqs 0`), with the reason recorded in the script.

Regenerated benchmark: 5 cases, 530 labelled regions, 81 true foreign (previously
588 / 73).

## The proposal, and why it was not adopted

`alienist calibrate` proposed `region_weight_composition` 0.4 -> 0.2; every other
region parameter came back unchanged.

Measured over all 530 labelled regions:

| `region_weight_composition` | at `high` (0.6) | at `medium` (0.35) | best F1 over grid | ROC AUC |
| --- | --- | --- | --- | --- |
| 0.4 (committed) | P 0.8667 / R 0.1605 / **F1 0.2708** | P 0.4821 / R 0.3333 / F1 0.3942 | 0.3942 | 0.6591 |
| 0.3 | P 0.8667 / R 0.1605 / F1 0.2708 | P 0.4821 / R 0.3333 / F1 0.3942 | 0.3942 | 0.6592 |
| 0.2 (proposed) | P 0.9231 / R 0.1481 / **F1 0.2553** | P 0.4821 / R 0.3333 / F1 0.3942 | 0.4000 | 0.6599 |

Three reasons to keep 0.4:

1. **At the thresholds the caller actually uses it is not an improvement.** The
   `medium` call is bit-for-bit identical; the `high` call gets *worse* on F1
   (0.2708 -> 0.2553), trading one true positive away to avoid one false positive.
2. **The gain that drove the search is not decision-relevant.** Best-F1 rises by
   0.006 and ROC AUC by 0.0008, both at a cut-off no call uses.
3. **It would damp the signal this benchmark under-represents.** Halving the
   composition weight weakens exactly the evidence that carries non-coding foreign
   DNA (islands with no usable protein hit). The reference here is a
   genomic-island set that is high-precision and low-recall, so it cannot speak
   for that population.

This mirrors the 2026-07-15 decision (commit `edccbc3`), where a proposed
`region_weight_taxonomy` change was likewise measured, found neutral at the
shipped thresholds, and rejected.

Insertion thresholds stay at their documented defaults: the benchmark labels only
one true foreign insertion, below the minimum the harness requires before moving
them.

## Benchmark movement, for the record

Region-caller metrics, old benchmark (capped alignments, pre-fix code) vs v1.6.0
(exhaustive alignments, fixed code). Both the inputs and the code changed, so this
is not a controlled comparison of the code alone.

| case | regions F1 (old) | regions F1 (v1.6.0) | note |
| --- | --- | --- | --- |
| crispr_cas9_knockin | 1.0 | 0.6667 | one extra candidate region |
| ecoli_mg1655 | 0.0 | 0.0 | no truth locus recovered in either run |
| ecoli_sakai | 0.2041 | **0.5376** | recall 0.119 -> 0.4386 |
| francisella_engineered | 0.6667 | 0.6667 | boundary Jaccard 0.2948 -> **0.9965**, correct donor |
| salmonella_lt2 | 0.1429 | 0.0 | more candidates from the exhaustive alignment |

The exhaustive alignments surface substantially more candidate regions
(e.g. Sakai 107 -> 220), which raises recall where truth is dense (Sakai) and adds
low-confidence candidates elsewhere. `ecoli_mg1655` and `salmonella_lt2` remain the
weak cases: their IslandPick truth loci are largely composition-only, the regime the
composition-only cap deliberately holds below a confident call.
