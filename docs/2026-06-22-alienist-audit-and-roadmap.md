# Alienist -- Functionality Audit & Improvement Roadmap

**Date:** 2026-06-22
**Status:** Approved (audit/roadmap only; no code changes in this cycle)

## Context

Alienist is a research-grade CLI prototype that determines the organism(s) in a DNA
assembly and detects foreign insertions (DIAMOND blastx vs UniProt -> best-hit
organism assignment -> insertion/deletion detection from alignment gaps -> GC
deviation). This document audits the tool for production readiness, scalability,
and UX, and critically assesses whether foreign-part detection can be improved
and whether DIAMOND is the right engine.

Decisions taken with the maintainer:
- Methodology: keep DIAMOND, improve the analysis layer (LCA, confidence
  scoring, compositional signal). Do not migrate aligners now.
- Scale target: single bacterial isolate assemblies (tens-hundreds of contigs,
  run interactively). Distributed/metagenomic scale is out of scope.
- UX: better CLI and usable outputs (no dashboard this cycle).
- Performance (raised priority): DIAMOND against full UniProt TrEMBL is too slow.
  Chosen strategy is a two-pass / tiered alignment (fast triage -> sensitive
  resolve only where needed), complemented by DB reduction.

---

## Part A -- Findings

Severity: P0 blocks reliable use/maintenance; P1 high-value; P2 nice-to-have.

### A1. Production readiness (weakest dimension)

- P0 -- Nothing is importable or testable. No module has an
  `if __name__ == "__main__"` guard; every script (`alienist/parse.py`,
  `align.py`, `build.py`, `metadata.py`, `uniprot_to_sqlite.py`, `alienist.py`)
  runs `argparse.parse_args()` and its full logic at module top level. This
  blocks unit tests, programmatic reuse, and the `console_scripts` entry point.
- P0 -- Broken packaging. `setup.py` binds `alienist=alienist:main` (points at the
  package, not `alienist.alienist:main`; and `main()` is a no-op stub at
  `alienist/alienist.py:122`). No `install_requires` (biopython undeclared), no pin,
  `description='no_description'`, and every module is also dumped on PATH via
  `scripts=[...]`. No `pyproject.toml`.
- P0 -- Silent pipeline failures. `alienist/alienist.py` dispatches submodules with
  `subprocess.call(' '.join(cmd), shell=True)` and ignores the return code
  (line 106). A failed DIAMOND/parse step does not stop or signal the pipeline.
  `shell=True` over a string-joined command is also an injection/quoting surface.
- P1 -- No tests, no CI. Validation is manual via `example_data/query.fasta`.
  No golden-output regression guard for the two synthetic insertions.
- P1 -- Error handling is print-and-exit. Pervasive
  `print('Terminating!'); sys.exit()` with no exit codes; bare `except:` in
  `parse.py` (SQL detection) and `uniprot_to_sqlite.py`. No `logging`.
- P1 -- No provenance. Output carries no record of parameters, tool versions, DB
  used, or timestamp -- results are not reproducible from artifacts.
- P2 -- Dead/stub code in the shipping path: `.calls.tsv` writer is an empty stub
  (`parse.py:1337-1361`); the conflict/summary block is disabled behind `if 0`
  (`parse.py:1078-1166`); the `tee` logging block in `alienist.py` is dead
  (`if 0`). CLAUDE.md references a non-existent `--custom_database` flag (the
  real one is `--do_not_split_id`).

### A2b. Alignment performance (P0 for the maintainer -- TrEMBL is too slow)

- Sensitivity is the dominant cost. `align.py` defaults to `--sensitive`
  (`align.py:23`), many times slower than `--fast`/`default`. Against full TrEMBL
  (~250M+ proteins) this is the primary bottleneck.
- No DB-size mitigation. The whole TrEMBL DB is searched at full sensitivity for
  every contig, including regions a fast pass would already resolve confidently.
  No clustering, no taxon restriction, no representative DB.
- Resource knobs unused. DIAMOND's `--block-size`/`--index-chunks` (the
  RAM-vs-speed lever), `--query-cover`/`--id` early cutoffs, and `--threads`
  (default `None` at `align.py:22`) are not tuned. `--max-target-seqs` is 25
  (a fast triage pass needs far fewer).
- TrEMBL also makes adjacent steps slow: building the SQLite metadata DB
  (`uniprot_to_sqlite.py`, BioPython `SwissProt.parse` + row-by-row inserts) over
  full TrEMBL is itself a long job, and the larger DIAMOND output inflates the
  `parse.py` memory peak (see A2).

### A2. Scalability (acceptable for the chosen single-isolate target)

- P1 -- Whole dataset in memory with ~2x peak. `parse.py` buffers every raw
  DIAMOND line (`diamond_raw_lines`) and builds `diamond_idx_hits` holding gapped
  `qseq`/`rseq` for every alignment before freeing them (lines 968-972). Fine for
  one isolate; the headroom shrinks fast with larger DBs / many hits.
- P2 -- 1361-line monolith. `parse.py` cannot be chunked, resumed, or partially
  tested. The same refactor that fixes A1 (functions + `main()`) unlocks
  per-contig streaming later.
- P2 -- `multiprocessing` correctness. Per-contig parallelism forces
  `get_context('fork')` (`parse.py:725`) and relies on copy-on-write globals;
  workable on Linux, fragile on macOS. Document as Linux-first.

### A3. Foreign-detection methodology (the substantive question)

Current chain: best-hit organism per coordinate range (`get_winner`,
`parse.py:510`) -> insertion = alignment gap >= `min_ins_del_size` -> identify
inserted protein via another same-contig hit -> "foreign" iff inserted protein's
family differs from the host's -> GC deviation as side evidence.

Blind spots and weaknesses:
- Protein-coding only. blastx cannot see non-coding insertions: IS elements,
  integrons, prophage non-coding regions, ncRNA, intergenic/regulatory inserts,
  repeats. A real foreign insert that isn't a recognizable protein is invisible.
  This is the single biggest detection gap.
- Single best-hit taxonomy is brittle. `candidate_winner =
  candidates_sorted[0][0]` (`parse.py:633`) picks one taxid; near-ties and patchy
  reference coverage flip the call. LCA over the top candidates is the
  established robust alternative -- and the lineage data is already loaded
  (`taxids_sID_entry[taxid]['organism_classification']`, `lineages_data`).
- Binary "foreign" = family mismatch. No confidence: a 71%-identity,
  barely-over-threshold insertion is reported the same as a clean 99% hit. HGT
  (genuinely cross-family genes that are not engineering) yields false positives
  with no way to rank them down.
- GC is a weak compositional signal. `global_functions.gc_content` collapses
  composition to one number; short inserts and similar-GC donors evade it.
  Tetranucleotide frequency / codon-usage deviation are stronger,
  database-independent signatures.
- Reference bias. SwissProt (~570k curated proteins) is small and skewed;
  "foreign vs not" is dominated by what's in the DB. The TSV loader
  (`parse.py:259`) already lets users supply TrEMBL/RefSeq/custom metadata --
  this is the mitigation lever, currently undocumented for this purpose.

### A4. Is DIAMOND the right engine?

For the protein-homology core, yes -- DIAMOND blastx is fast, sensitive enough,
and already integrated. The limitation is not DIAMOND; it is (a) using only a
translated-protein view and (b) a thin analysis layer on top. Per the agreed
scope we keep DIAMOND and invest in the analysis layer. For the record, future
options (out of scope now) are noted in Part C: MMseqs2 (built-in LCA taxonomy),
a nucleotide layer (minimap2 / Kraken2 / sourmash) to cover the non-coding blind
spot, and NCBI FCS-GX as the purpose-built benchmark.

### A5. UX

- Subprocess dispatch makes the tool feel like loose scripts; flags differ in
  style across submodules. No progress feedback beyond `ln % 100000` prints.
- Outputs are several TSVs with overlapping content, one empty (`.calls.tsv`),
  and the conflict report is disabled -- the user must assemble the story by hand.
- No single human-readable "what did this run find" summary.

---

## Part B -- Prioritized Roadmap (sequenced)

Tracks are ordered so each unblocks the next. Track 1 is the prerequisite for
everything (you cannot test methodology changes against a monolith that runs at
import).

### Track 1 -- Foundation: make it testable and packaged (P0)
1. Refactor each submodule to wrap top-level logic in a `def main(argv=None)`
   plus `if __name__ == "__main__": main()`. Smallest-blast-radius version: keep
   one file per submodule, just indent the body into `main()`. Critically,
   `parse.py`'s analysis functions (`get_winner`,
   `get_seq2_content_ranges_in_seq1_gaps`,
   `global_functions.computeOvlpRanges_wIdxs`) become independently importable.
2. Fix packaging: add `pyproject.toml` with `install_requires=["biopython"]`,
   real metadata, and `console_scripts = alienist = alienist.alienist:main`; implement
   a real dispatcher `main()`. Document DIAMOND as an external system dependency.
3. Propagate failures: in `alienist/alienist.py` check `subprocess` return codes and
   exit non-zero on failure; drop the dead `tee`/`if 0` blocks. Move to
   `subprocess.run([...], check=True)` with list args (no `shell=True`).
4. Test scaffold (pytest): unit tests for the pure functions (overlap ranges,
   `gc_content`, gap->INS/DEL calling) plus one end-to-end golden test that runs
   the pipeline on `example_data/query.fasta` and asserts the AMPC and Cry
   insertions are detected. Add a tiny committed DIAMOND output fixture so
   `parse.py` can be tested without running DIAMOND.
5. CI (GitHub Actions): matrix py3.10+, install DIAMOND via conda, run
   `py_compile` plus pytest on the fixture/golden test.
6. Replace `print('Terminating!')` with `logging` and meaningful exit codes;
   remove bare `except:`.

### Track 2 -- Alignment performance for TrEMBL (P0 for the maintainer)
Headline: two-pass / tiered alignment plus DB reduction. Mostly isolated to
`align.py` and a new orchestration step, so it can largely proceed in parallel
with Track 1.

0. Profile first. Time each stage (DIAMOND align, metadata build/load, parse) on
   a representative isolate vs TrEMBL, to confirm DIAMOND align is the dominant
   cost before investing -- and to catch the metadata-build cost (A2b).
1. Two-pass / tiered alignment (primary win):
   - Pass 1 -- triage: `diamond blastx --fast` (or `--mid-sensitive`),
     `--max-target-seqs ~5-10`, with `--query-cover`/`--id` cutoffs, over all
     contigs. Feed into the existing `get_winner` pipeline to assign organisms.
   - Select regions of interest: insertion candidates, low-coverage spans, and
     conflict regions left by pass 1 -- the only places that need sensitivity.
   - Pass 2 -- resolve: extract just those query sub-regions and run
     `diamond blastx --very-sensitive` against them (small query -> fast even at
     high sensitivity). Use results for insertion identification.
   - Merge. Requires orchestration in `alienist.py` and splitting `parse.py`
     organism-assignment vs insertion-ID phases (a clean by-product of the
     Track 1 refactor). This preserves recall where it matters while cutting the
     bulk cost.
2. TrEMBL DB reduction (complements pass 1): build a clustered representative DB
   (`diamond cluster`/`deepclust` or `mmseqs linclust`, e.g. 50-90% identity) for
   the fast triage pass; reserve full TrEMBL only for the sensitive pass 2 if
   needed. Drastically shrinks the pass-1 search space.
3. DIAMOND resource tuning: expose and tune `--block-size (-b)` larger plus
   `--index-chunks (-c) 1` (fewer DB passes, faster, more RAM -- a major lever on
   a big-RAM box), default `--threads` to all cores, allow `--tmpdir` on fast
   local disk.
4. Early cutoffs cut downstream cost too: `--query-cover`/`--id` prune weak hits,
   shrinking the DIAMOND output and directly easing the `parse.py` memory peak
   (A2).
5. (Recorded, out of scope: a k-mer pre-screen -- sourmash/Kraken2 -- to pick a
   rough organism and then `--taxonlist`-restrict DIAMOND. This is the nucleotide
   layer deferred in Part C.)

### Track 3 -- Detection methodology (P1, the core ask)
All additive; keeps DIAMOND and the existing winner pipeline.
1. LCA taxonomy assignment. Add an LCA over candidates within an identity margin
   of the top hit in `get_winner` (reuse `taxids_sID_entry[...]
   ['organism_classification']`). Emit both the best-hit call and an LCA rank
   plus the margin, so ambiguous contigs are visible instead of silently
   resolved.
2. Insertion confidence score plus label. Replace the binary `foreign_insertion`
   with a 0-1 score combining: insertion identity (`insertion_ident`), insert
   coverage of the donor protein (`r_aln_frac`/completeness), taxonomic distance
   (family vs genus vs order mismatch), and `gc_deviation`. Output `confidence`
   and a `call` (high/medium/low) column in `.ins.tsv`. This directly down-ranks
   HGT and barely-over-threshold artifacts.
3. Compositional signal beyond GC. Add a `tetranucleotide_deviation` (z-score of
   the insert's 4-mer profile vs the host contig) helper alongside `gc_content`
   in `global_functions.py`; feed it into the confidence score and surface it as
   a column. Database-independent corroboration.
4. Document reference choice as a first-class knob. A short guide: when/why to
   point `--metadata_format tsv` at TrEMBL/RefSeq/custom DBs to reduce reference
   bias; note the identity/coverage thresholds that matter.
5. Validation harness. Extend the golden test into a small labelled benchmark
   (the two known inserts plus a couple of negative controls) reporting
   precision/recall, so methodology changes are measured, not asserted.
   [DONE 2026-06-26] Implemented as `alienist calibrate` (`alienist/calibrate.py`):
   pairs parse `*.ins.tsv` outputs with per-case `truth.json`, reports
   precision/recall + ROC/PR over the confidence threshold, and writes the chosen
   high/medium cut-offs to `alienist/_calibration.json`. A follow-up statistical pass
   also put the composition scan on a robust-z + Benjamini-Hochberg FDR footing,
   replaced the raw tetranucleotide metric with a usage-deviation z-score (length
   gated), and made `insertion_confidence` drop missing signals instead of imputing
   a favourable default (the score is documented as a heuristic index, not a
   probability).

### Track 4 -- UX and outputs (P1/P2)
1. Finish the stubbed outputs: implement `.calls.tsv` (merge INS/DEL sorted by
   coordinate) and re-enable the conflict/summary logic currently behind `if 0`
   (`parse.py:1078-1166`) as a supported `.query_conflicts.tsv`.
2. One run summary: a `<basename>.summary.txt` -- dominant organism(s),
   contig/bp counts, conflicts, and a ranked list of high-confidence foreign
   insertions. The "what did this run find" view.
3. Provenance manifest: write `<basename>.run_info.json` capturing CLI args,
   Alienist version, DIAMOND version, DB path/size, and timestamp.
4. Progress and consistent flags: replace modulo prints with a light progress
   indicator; align flag naming/help across submodules. Fix the CLAUDE.md
   `--custom_database` -> `--do_not_split_id` doc error.

### Track 5 -- Scalability (P2, modest for single-isolate)
1. Drop the double buffer: stream the DIAMOND parse instead of holding
   `diamond_raw_lines` and `diamond_idx_hits` simultaneously (enabled by the
   Track 1 refactor). Lower priority given the target scale.
2. Document the Linux-first `fork` assumption for `--threads > 1`.

---

## Part C -- Out of scope this cycle (recorded for later)

- Nucleotide / non-coding layer (the biggest remaining detection gap): minimap2
  or k-mer classification (Kraken2 / sourmash) to catch foreign DNA that isn't a
  recognizable protein.
- Aligner evaluation: MMseqs2 as a DIAMOND alternative with native LCA taxonomy.
- NCBI FCS-GX benchmark to position Alienist and borrow design ideas.
- HTML/Plotly report or Dash dashboard for interactive exploration.

---

## Verification

When Track 1+2 are later implemented, end-to-end validation is the golden test:
run the full pipeline on `example_data/query.fasta` and assert (a) the AMPC
E. coli insertion in `SECA_FRATN` and (b) the B. thuringiensis Cry recombination
are both detected, now with confidence scores and an LCA-aware organism call.
