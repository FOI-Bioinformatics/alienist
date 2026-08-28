# v1.7.0 remediation: measurements and decisions (2026-08-28)

v1.6.0 was a large audit-remediation release authored and self-reviewed by a
single agent and never independently reviewed. A follow-up audit re-examined the
released code and found that the release had introduced regressions of its own.
This note records what was measured, what moved, and two claims that had to be
withdrawn after measurement contradicted them.

## Benchmark method

Five labelled cases in `~/alienist_bench/cases` (IslandPick genomic islands for
Salmonella LT2, *E. coli* MG1655 and O157:H7 Sakai; the engineered *Francisella*
example; a CRISPR/Cas9 knock-in), exhaustive alignments, `--tile 50000`.

Two comparisons were run, and the distinction turned out to matter:

- **Uncontrolled** — regenerate the alignments, then compare. This mixes the code
  change with DIAMOND's own behaviour.
- **Controlled** — hold the cached alignments fixed and re-parse with the new
  code. This isolates the parse-side change completely.

## DIAMOND is not byte-reproducible on this input

Running `alienist align` twice with **identical code and identical settings**:

```
run 1: 182774 rows
run 2: 182773 rows
differing rows: 1   (sp|Q8LPW2|RT13_SOYBN 296078-296395)
```

A borderline alignment near a scoring threshold appears in one run and not the
next under block-based threading. Any comparison that regenerates alignments
therefore carries about one row of noise per genome, and region false-positive
counts shift with it (Sakai +3, MG1655 -2 between two such runs, with recall
identical everywhere).

**Consequence for future work:** characterization/golden tests must fix the
alignment as an input rather than regenerate it. The planned golden suite already
does this — it drives `parse` from hand-built alignments.

## Withdrawn claim 1: the dedup fix "recovers alignments"

The tiled de-duplication regression is real and is proven deterministically: with
the previous implementation, three HSPs of one subject where each overlaps its
neighbour collapse to a single row, and the same three yield 1 or 2 rows
depending on arrival order. The unit tests covering this fail against the old
code.

It was initially reported as recovering a specific alignment on real data
(182773 -> 182774 rows, the soybean hit above). **That attribution was wrong** —
the same row appears and disappears between two runs of identical code. On this
benchmark the fix's effect is not measurable above DIAMOND's noise: the chained
pattern evidently does not arise in these five genomes at this tile size.

Honest statement: the regression is proven in principle and unquantified in
practice here. The fix still matters, because an ortholog family or tandem array
hit across tiles is exactly the chained shape, and the failure mode is silent,
order-dependent loss of real loci.

## Withdrawn claim 2: the assigned-bp fix "changes nothing"

The `union_bp` change was first reported as output-neutral, on the basis that
per-contig `numBP_uniq` did not move across 26 assignment rows. That measurement
was taken at the wrong site.

The controlled re-parse shows both readings are right about their own site:

- **Per-contig `numBP_uniq` is genuinely unaffected.** `_winner_ranges` already
  coalesces touching segments upstream (`parse.py:167`), so the old per-segment
  sum already equalled the union.
- **The family/genus roll-ups *are* affected.** They concatenate ranges from
  several assignment iterations, which can overlap, and the old code added
  per-iteration totals rather than unioning the concatenation.

| case | `.query_conflicts.tsv` |
| --- | --- |
| crispr_cas9_knockin | 2 bp removed |
| ecoli_mg1655 | 41 bp removed |
| ecoli_sakai | 187 bp removed |
| francisella_engineered | unchanged |
| salmonella_lt2 | 574 bp removed |
| **total** | **804 bp across all five cases** |

Examples: Sakai's chromosome-level *Enterobacteriaceae* total goes
1,973,359 -> 1,973,239 bp; Salmonella LT2's goes 1,782,495 -> 1,781,958 bp, with
its *Salmonella* and *Escherichia* genus totals dropping 9 and 28 bp.

Every other output file is byte-identical across all five cases: `.query.tsv`,
`.ins.tsv`, `.calls.tsv`, `.composition.tsv`, `.summary.txt` and
`.foreign_regions.tsv`.

So the audit's mechanism was correct and the magnitude was overstated: 804 bp
across five genomes, not "thousands" per run, confined to reported family/genus
totals. No call, coordinate or
confidence moves.

## Real-data ground truth

`tests/test_realdata.py` had not run since before v1.6.0: it was gated on a
database directory that does not exist on this machine, while a usable Swiss-Prot
database sat elsewhere. With directory discovery added it runs and passes:

```
ALIENIST_REALDATA=1 python -m pytest tests/test_realdata.py -q
5 passed, 1 skipped in 76.21s
```

It confirms the documented ground truth on the authentic *Francisella* genome —
the organism call, the AmpC *E. coli* insertion in SecA on contig ...018 within
16000-16300, the *Bacillus* Cry recombination conflict on ...019, the
reference-bias columns and the composition scan. The one skip is the
taxdump-gated rank-aware case. That span assertion is exactly what v1.6.0's
drift-free coordinate work changed and had never been checked against real data.

**Caveat:** the suite's own alignment step hung at 0% CPU for 26 minutes with
`--max_target_seqs 0` and default threads — the stall documented for high thread
counts in `docs/usage.md`. It completed in 203 s with `--threads 2
--block_size 2.0`. The fixture can therefore hang on some machines; worth pinning
conservative settings or documenting the hazard next to the opt-in command.

## Calibration

Unchanged. Nothing in this audit is a calibration finding, and the precedent from
`docs/2026-08-17-recalibration.md` stands: adopt a change only on held-out
improvement at the shipped thresholds.
