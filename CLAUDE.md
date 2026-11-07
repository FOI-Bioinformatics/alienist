# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Alienist is a bioinformatics tool that determines the organism(s) present in a DNA sequence assembly and detects foreign insertions. It works by aligning query sequences against UniProt protein databases using DIAMOND, then classifying organisms and identifying contamination or inserted sequences.

## Installation

```bash
# Dependencies (via conda/mamba; python pinned to a version CI tests)
mamba create -n alienist -c conda-forge -c bioconda python=3.13 diamond 'biopython>=1.88'
mamba activate alienist

# Install package (not on PyPI; run from a clone)
pip install .
```

## CLI Usage

The `alienist` command dispatches to submodules via subprocess:

```bash
alienist download        # Fetch (and optionally --build) reference databases
                       # (swissprot/trembl/uniref90/uniref50/taxdump/gtdb/ncbi-viruses).
                       # Resumable (curl/wget when present, else a stdlib HTTP Range
                       # fallback); download-only by default, --build produces the
                       # ready-to-use .dmnd/.sql/TSV/extracted taxdump
alienist build           # Build DIAMOND database from UniProt FASTA
alienist metadata        # Build SQLite metadata database from UniProt .dat
alienist uniref_metadata # Build TSV metadata from a UniRef FASTA (resolves lineage
                       # from an NCBI taxdump). Lets UniRef90/50 be used directly
alienist cluster         # Build a reduced "representative" DIAMOND database
                       # (clustering) for use as the fast-pass database of "screen"
alienist align     # Run DIAMOND blastx alignment
alienist parse     # Classify organisms and detect foreign sequences
alienist report    # Render a self-contained HTML/Plotly report from a parse output dir
                 # (requires the optional "report" extra: pip install ".[report]")
alienist screen    # Two-pass workflow: fast align over the whole assembly (optionally
                 # against a reduced --fast_database), then a sensitive re-alignment
                 # restricted to unidentified insertion regions, and with a reduced
                 # --fast_database to identified ones and their host genes (much faster against
                 # large databases like TrEMBL; --fast_metadata names a differently named
                 # fast database, e.g. UniRef next to UniProt). Forwards an explicit subset of parse's
                 # options (declared once in alienist/cli_args.py); --threads is DIAMOND's,
                 # --parse_threads sets the parse worker count
alienist calibrate # Tune the insertion and foreign-region call thresholds and the region
                 # weights against a labelled benchmark (parse outputs + per-case
                 # truth.json). Reports precision/recall + ROC/PR and can write
                 # alienist/_calibration.json
alienist evaluate  # Quantify performance against a labelled benchmark: FN-aware
                 # insertion precision/recall/F1, organism-assignment accuracy, and
                 # composition-scan recall vs genomic-island truth (markdown + JSON)
alienist classify  # Nucleotide/k-mer taxonomic layer (optional "classify" extra:
                 # sourmash). Names foreign DNA with no protein hit by classifying the
                 # flagged regions (unidentified insertions + anomalous composition
                 # windows) against a sourmash reference DB -> <basename>.region_taxonomy.tsv
```

## Architecture

**Subprocess-based pipeline**: The main entry point (`alienist/alienist.py`) dispatches to submodules by running them as modules (`python -m alienist.<submodule>`) via `subprocess.run()`, checking return codes so failures propagate. Each submodule exposes a `main()` and runs standalone.

**Pipeline flow**: `build` -> `metadata` (optional) -> `align` -> `parse`, or
`build` -> `metadata` -> `screen` (which orchestrates a tiered two-pass `align`
+ `parse` internally for speed against large databases).

**Key modules**:
- `parse.py` - Core analysis engine. Performs iterative organism assignment, overlap computation, insertion/deletion detection, and conflict analysis. This is where most logic lives.
- `uniprot_to_sqlite.py` - Converts UniProt .dat metadata to SQLite for faster lookups.
- `global_functions.py` - Shared utilities (file reading, organism name parsing).

**Performance notes**: `parse` streams the DIAMOND file twice (collect subject IDs,
then parse) rather than buffering it, so the large gapped sequences are not held in
two copies. `--threads > 1` parallelises per-contig assignment: fork on Linux (workers
inherit the lookups by copy-on-write), spawn on macOS (where fork after BioPython/sqlite
is unsafe). The context is handed to workers explicitly, so both start methods produce
byte-identical output. The speedup saturates early -- roughly 1.5x on a 22-contig
benchmark case, reached at `--threads 2` -- because one long contig bounds the run;
higher values add serialisation cost without further gain.

**Data flow in parse.py**:
1. Parse DIAMOND alignment output into `diamond_idx_hits` dict
2. Load UniProt metadata (from .dat or .sql) into `swissprot_data`
3. Group alignments by contig (`ctg_diamond_idxs`)
4. Iteratively assign organisms via `get_winner()` best-hit selection; an exact tie
   goes to the lowest taxid, so results do not depend on DIAMOND's row order (also
   reports an LCA over organisms that tie within `--lca_margin`, exposing taxonomic
   ambiguity)
5. Compute overlap ranges to detect organism conflicts
6. Detect insertions/deletions through alignment gap analysis
7. Score each identified insertion (`.ins.tsv` `confidence`/`call` columns) by
   combining taxonomic distance, compositional deviation (GC + tetranucleotide-usage
   deviation z-score), and identification quality (identity + donor coverage). The
   score is a heuristic evidence index in [0,1] (NOT a probability); missing signals
   are dropped and weights renormalised over what is present (`n_signals`/`evidence`
   columns record this). Weights/thresholds live in `global_functions.STAT_PARAMS`
   and are calibratable via `alienist/_calibration.json` (see `alienist calibrate`).

**Database flexibility**: Supports raw UniProt `.dat.gz`, pre-built SQLite (`.sql`), and generic TSV metadata (`--metadata_format tsv`). For custom (non-UniProt) databases whose sequence headers contain `|` characters, use the `--do_not_split_id` flag to skip UniProt-style entry-name splitting.

**UniRef option**: UniRef (UniRef100/90/50) is pre-clustered UniProt and a ready-made
reduced database for the fast pass of `screen` (an alternative to running `cluster`
on TrEMBL). UniRef ships FASTA/XML rather than `.dat`, so `uniref_metadata` converts
a UniRef FASTA into the TSV metadata `parse` accepts. The lineage it writes follows
the UniProt OC convention (ends at the genus; the species and below are dropped) so
`parse`'s positional family/genus rule reads the right ranks, and it adds `family`/
`genus` columns resolved by true rank, which `parse` prefers (`rank_family`/
`rank_genus` entry keys; an empty value is "unresolved", the `no_fam`/`no_genus`
placeholder). When either family is unresolved, `families_differ` decides from the
lineages: different when they diverge, not when one is an ancestor of the other or
no lineage is known; whole-contig detection compares against the largest *resolved*
family, never the placeholder. Without a taxdump the lineage is written empty, so
nothing is called foreign by family. UniRef
taxonomy is the cluster's common (LCA) taxon, so a cluster can have no genus or even
no family -- UniRef90 stays specific, UniRef50 is coarser. `taxonomic_distance`
returns None (no evidence, signal dropped) when one lineage is an ancestor of the
other or empty, rather than scoring the depth difference as distance.

## External Dependencies

- **DIAMOND** - External binary for fast protein alignment (must be on PATH)
- **BioPython** - SwissProt and SeqIO parsing
- **SQLite3** - Metadata database (stdlib)

## Outputs (parse / screen)

Per run, written to `<output>/<basename>.*`:
- `.query.tsv` - per-contig organism assignments (incl. `lca`, `num_tied_candidates`,
  and `resolved_rank`/`assignment_confidence` signalling reference-bias limits)
- `.foreign_regions.tsv` - unified foreign-region caller (`alienist/regions.py`): fuses
  every signal (foreign/suspect insertions, non-host organism-conflict subranges,
  anomalous composition windows, protein-free `unassigned` regions, mobility genes, and
  whole-contig `foreign_contig` calls where a contig's dominant family differs from the
  genome's) into
  one ranked list of regions with an `evidence_types`, `confidence`/`call`, top donor,
  `host_family`/`host_confidence`, a flanking target-site duplication (`tsd`) and,
  after `alienist classify`, the nucleotide-layer taxon and its host relation
  (`nucleotide_taxon`/`nucleotide_relation`) and any smaller non-host match
  (`nucleotide_nonhost_taxon`/`nucleotide_nonhost_bp`, reported only, not scored). Detects foreign DNA that does not interrupt a single
  gene (intergenic, multi-gene islands, prophage, contig-edge). The taxonomy signal is
  damped by host assignment confidence; `region_*` weights in `STAT_PARAMS` are
  calibratable. Off with `--no_foreign_regions`; `--region_merge_gap` coalesces features.
  `--min_donor_identity` lets a divergent foreign organism (below `--expected_ident`) win
  its range and appear here; low values also admit distant homologues of host proteins
  (figures in `docs/usage.md`), and `parse` warns when such an organism becomes the largest. A target-site duplication flanking a foreign insert adds a
  bounded corroboration bonus (`tsd` column; `region_tsd_bonus`) once the repeat is at
  least `tsd_min_length` bp (default 5; shorter repeats are common by chance)
- `.ins.tsv` - identified foreign insertions with GC deviation + `tetra_zscore` (both
  measured against the contig with the insert excised; GC only when at least
  `gc_min_host_length` bp, default 400, of host remain), a
  `confidence`/`call` plus `n_signals`/`evidence` (which signals contributed), a
  `mobility_evidence` tag (integrase/transposase/recombinase/phage/conjugation, from
  the donor protein description; after IslandPath-DIMOB it promotes a within-family
  insert toward foreign), a `divergence_rank`/`foreign_call` (foreign/suspect/native),
  a `flank_direct_repeat` (length of a direct repeat flanking the insert -- a
  target-site duplication, the structural hallmark of transposon/IS integration;
  needs `--query`), and a `codon_bias` (synonymous codon-usage distance of the insert
  vs the host genome, an HGT signal complementary to GC/tetranucleotide; needs `--query`)
- `.query_conflicts.tsv` - contigs assigned to more than one family/genus
- `.calls.tsv` - INS/DEL calls (short/large), sorted by start within each contig; every
  per-contig output lists contigs in name order, so outputs do not depend on alignment row order
- `.calls_overview.tsv` - call counts
- `.summary.txt` - human-readable run summary (dominant organisms, conflicts, ranked foreign insertions)
- `.run_info.json` - provenance manifest: version, command, input SHA-256 checksums,
  DIAMOND version/command (ingested from the align `.align_info.json` sidecar), full
  parameters, the effective `STAT_PARAMS`, execution environment (Python/platform/git)
  and mode (sequential/`fork xN`/`spawn xN`), and counts
- `.ins_regions.tsv` - only with `--emit_ins_regions` (ROIs for the two-pass `screen`)
- `.composition.tsv` - written by default when `--query` is given, disable with
  `--no_composition_scan` (sliding-window GC/tetranucleotide
  anomaly scan, independent of protein hits). Robust z (median/MAD, leave-one-out) per
  window with a `p_value` and a genome-wide Benjamini-Hochberg `q_value`; a window is
  `anomalous` at `q_value <= --composition_fdr` (default 0.05). Contigs too short to
  estimate a background are emitted with `reason=too_short`/`too_few_windows` and
  `tier=untestable` rather than silently dropped. The overlapping windows are
  autocorrelated, so the FDR is approximate. SigHunt/Alien_hunter-inspired tuning
  (`--composition_background local`, `--composition_informative`, `--composition_score
  dias`) is available; defaults reproduce the whole-contig behaviour.
- `.region_taxonomy.tsv` - only with `alienist classify` (or `screen --sourmash_db`):
  per-flagged-region sourmash best-match organism, the fraction of that reference
  matched (`f_match`), the shared bases (`match_bp`), and a `host_relation`
  (foreign/weak/host) flag - the nucleotide identity for foreign DNA with no protein hit.
  The relation compares the match's genus (first capitalised name token that is not an
  accession, a rank/qualifier word, a viral word or a family/order name) with the
  dominant organism's;
  a phage/virus match is foreign (phage are named after their host), but one foreign by
  its viral name alone (host genus or no genus) is `weak` below
  `MIN_VIRAL_NAME_F_MATCH` (0.1) of the reference covered; a
  name with no recognisable genus is blank; a foreign match sharing less than
  `--min_foreign_bp` (default 3000) is `weak`, with no score bonus, and `classify` warns
  when no region matched the host genus. `nonhost_taxon`/`nonhost_bp` report a
  smaller non-host match below a best match that is not foreign; it can rest on one
  hash, so it does not affect the relation or the score. Regions with identical sequence are
  sketched once (sourmash names outputs by md5).
  `--sourmash_db` accepts several databases at once, each searched by its own
  `multigather` (sourmash 4.9.4 can crash on databases of different scaled values
  searched together), with matches merged by the fraction of the region they hold, and
  virus-named references above 1 Mb ignored (`MAX_VIRAL_GENOME_BP`); the recommended pair is GTDB R226
  (bacteria/archaea, scaled=1000) + NCBI-viruses 2025.01 (phage, scaled=50, use
  `--scaled 50`), since islands are often prophage. Download URLs are in
  `alienist/classify.py`'s module docstring.

**Optional rank-aware / composition inputs**: `parse --taxdump <dir>` (NCBI
`nodes.dmp`/`names.dmp`) resolves family/genus by true rank and grades the foreign
call by divergence rank (backward-compatible positional fallback when absent).
`parse` runs the standalone compositional anomaly detector by default when `--query`
is given (`--no_composition_scan` disables it).
`align --tile <bp|auto>` is the fast whole-genome alignment mode (per-region hit cap via
tiling + coordinate remap), an alternative to the exhaustive default.

## Testing

A pytest suite lives in `tests/`. Run with `python -m pytest`. CI
(`.github/workflows/ci.yml`) runs on pull requests only, as one job on Python 3.12
and 3.13: ruff, then the whole suite with DIAMOND and sourmash installed (coverage
floor 75), and on 3.12 a wheel build with an installed-package smoke test. The macOS
spawn path is not run in CI; run the suite locally on macOS before a release.

Releases: a reviewed `release/X.Y.Z` PR bumps the version in `pyproject.toml` and
`alienist/__init__.py` and promotes the changelog; after it merges, run the manual
`Release` workflow (version, and `ref` = the release merge commit if `main` has moved
on), which checks `.github/scripts/prepare_release.sh`'s conditions, tags `vX.Y.Z` and
publishes the GitHub release (notes: `docs/releases/vX.Y.Z.md`, else the changelog).

- `tests/_synth.py` - shared, deterministic (LCG-seeded) builder for synthetic
  sequences: proteins, GC-controllable synonymous back-translation, non-coding DNA,
  a real-DIAMOND genome builder (`SpikeCase`) and a hand-built parse-only insertion
  builder (`InsertionCase`). Consolidates helpers the older tests used to duplicate.
- `tests/test_spikein.py` (DIAMOND-gated) - genome-structure scenarios: negative
  control, cross-organism contamination, recombination conflict, non-coding blind spot.
- `tests/test_spikein_insertions.py` (no DIAMOND) - foreign-insertion scenarios with
  machine-readable ground truth: AMPC-like insertion, engineered marker, transposon,
  engineered-vs-ancient-HGT confidence ordering, same-family paralog (not foreign),
  reverse strand, multiple insertions, negative GC deviation. Hand-built gapped
  alignments make these deterministic (DIAMOND's identity through a synthetic gap is
  sequence-dependent and would be flaky).

Note: DIAMOND-gated insertion *construction* is unreliable (its per-column identity
through a synthetic insert gap varies and can drop below the assignment threshold),
which is why insertion-detection cases hand-build the alignment.

- `tests/test_realdata.py` (opt-in) - authentic end-to-end validation of the real
  `example_data/query.fasta` against a real Swiss-Prot DIAMOND DB + SQLite metadata;
  asserts the documented ground truth (Francisella; the AMPC E. coli insertion on
  contig ...018; the Bacillus Cry recombination conflict on contig ...019). Skipped
  unless `ALIENIST_REALDATA=1` and `swissprot.dmnd`/`swissprot.sql` are present in
  `ALIENIST_SWISSPROT_DIR` (else `~/alienist_bench/db`, then `~/Desktop/UniProt`). Caches the exhaustive
  alignment as `example_query.blast` so reruns only re-parse.
- `tests/test_composition.py` (no DIAMOND) - sliding-window scan: island flagged at
  FDR, background not, p/q-values present, short contigs reported untestable.
- `tests/test_calibrate.py` (no DIAMOND) - the calibration harness: insertion
  matching (foreign/negative/unlabelled), precision/recall + ROC, threshold choice,
  and an end-to-end evaluate() over a synthetic on-disk benchmark case.
- `tests/test_evaluate.py` (no DIAMOND) - the performance-evaluation harness: truth
  normalisation (GFP/genomic-island shapes), FN-aware detection precision/recall,
  organism-assignment accuracy, composition-scan island recall, region-taxonomy metric,
  mobility classifier. `tests/eval/build_benchmark.py` assembles cases from the cached
  test-data outputs.
- `tests/test_classify.py` (sourmash-gated) - the nucleotide layer: ROI reading/merging,
  foreign-vs-host token logic, and an end-to-end sourmash run that names a planted
  foreign donor and flags it foreign (skipped when the sourmash CLI is absent).
- `tests/test_global_functions.py` - the pure stats: robust leave-one-out z,
  Benjamini-Hochberg q-values, tetranucleotide length gate, the
  evidence/weight-renormalisation behaviour of `insertion_confidence`, the
  drift-free `iter_query_positions` walk, and the tiled-hit de-duplication.
- Further suites: `tests/test_parse_engine.py` / `tests/test_parse_insertion.py`
  (in-process parse engine and insertion fixtures), `tests/test_rank_aware_parse.py`
  (taxdump-graded calls), `tests/test_coordinate_frames.py` (content-vs-MSA frame
  correctness incl. planted TSDs), `tests/test_regions.py` and
  `tests/test_whole_contig.py` (region caller), `tests/test_failure_paths.py`
  (crash/silent-failure hardening), `tests/test_truncated_inputs.py` (truncated gzip
  and alignment inputs), `tests/test_input_diagnostics.py` (unreadable metadata and
  query files, `--query` mismatch), `tests/test_robustness.py` (input validation,
  binary guards, tiling guard), `tests/test_screen.py` + `tests/test_screen_args.py`
  (two-pass orchestration and option forwarding), `tests/test_cli.py`,
  `tests/test_pipeline.py`, `tests/test_cluster.py` (DIAMOND-gated),
  `tests/test_download.py`, `tests/test_uniprot_to_sqlite.py`,
  `tests/test_uniref_metadata.py`, `tests/test_taxonomy.py`,
  `tests/test_report.py` (plotly-gated), `tests/test_packaging.py`
  (calibration ships as package data), `tests/test_synth.py`,
  `tests/test_golden_outputs.py` (parse outputs byte for byte against committed
  fixtures), `tests/test_properties.py` (hypothesis invariants of the pure stats; it
  samples randomly, so run several `--hypothesis-seed` values after a stats change),
  `tests/test_types.py` (declared dict shapes match their producers),
  `tests/test_output_order.py` (outputs independent of alignment row order),
  `tests/test_benchmark_builder.py` (`tests/eval/build_region_benchmark.py`).
