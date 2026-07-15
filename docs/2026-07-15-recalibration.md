# Foreign-region calibration re-validation (2026-07-15)

The foreign-region caller's weights and thresholds (`alienist/_calibration.json`) were
re-validated after the correctness, provenance, robustness and detection work of the
1.4.x cycle, in particular after the compositional anomaly scan became a default and the
target-site-duplication / codon-usage signals were added.

## Method

The five benchmark cases were re-parsed with the current parser (composition scan on):
the IslandPick reference genomic islands (Salmonella LT2, *E. coli* MG1655, *E. coli*
O157:H7 Sakai), the engineered *Francisella* example, and a CRISPR/Cas9 knock-in. Cached
DIAMOND alignments were reused (parser changes do not affect the alignment); the
*Francisella* alignment was regenerated because the cached one was truncated.

`alienist calibrate` was re-run over the regenerated outputs (588 labelled regions, 73
true foreign). Each candidate weight vector was re-scored through `regions.score_region`
and compared to the committed parameters, both on aggregate precision/recall and
per-region (does any *true* region called under the committed parameters drop below a
call threshold under the candidate?).

## Result — no change adopted

- **Region weights/thresholds: kept.** The F1-max search proposed lowering
  `region_weight_taxonomy` from 0.60 to 0.40. Re-scoring the whole benchmark showed this
  change produces **identical** precision/recall at both the medium (>=0.35) and high
  (>=0.60) thresholds — `tp/fp/fn` unchanged, **zero** true regions demoted. The primary
  taxonomy+composition blend renormalises over whichever signals are present, so on this
  benchmark (most regions carry taxonomy *or* composition, rarely both strongly) the
  weight ratio does not move any call. The proposal is therefore one of many equivalent
  F1 optima, not a measured improvement — and lowering the taxonomy weight would reduce
  the score of taxonomy-driven cross-family calls (e.g. the *Francisella* Bacillus Cry
  recombination conflict) in cases the IslandPick benchmark under-represents. Under a
  do-not-regress bar it was not adopted.

- **Insertion thresholds: kept at defaults.** The benchmark has only one labelled true
  foreign *insertion* (the *Francisella* AmpC), below the minimum labelled count with both
  classes required before a threshold is moved off its default. The proposed
  `confidence_high`/`confidence_medium` were not written.

- **New signals.** The target-site-duplication region bonus (`region_tsd_bonus`, 0.10) is a
  bounded corroboration that only ever raises the score of an already-flagged region, so it
  needs no benchmark calibration; the codon-usage `codon_bias` is reporting-only.

## Operating point

The committed calibration sits at a deliberate precision/recall balance: compositional-only
anomalies (the majority of true genomic islands) are surfaced as low-confidence candidates
rather than confident calls (`region_composition_only_cap` = 0.30), trading region recall
for precision on the confident tier. Raising recall on those islands would lower precision;
this trade was left unchanged. See `docs/2026-07-12-region-calibration.md` for the original
calibration.
