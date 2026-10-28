# Alienist 1.9.0: function audit, bug findings, gap and SWOT analysis (2026-10-28)

Scope: every module in `alienist/` (8,685 lines) read in full; the core engine
(`parse.py`, `global_functions.py`, `regions.py`) by the lead reviewer, the
remaining seventeen modules by two parallel reviewers whose findings were
re-checked against the source and, where possible, reproduced. Baseline on this
machine: `python -m pytest` gives 505 passed, 18 skipped (DIAMOND and sourmash
absent); `ruff check` clean. Previous audits (2026-06-22, 2026-10-12) closed all
their findings; nothing below duplicates them.

Severity: **S1** wrong scientific result or silent data corruption on a
documented workflow; **S2** crash or wrong result on a realistic input; **S3**
degraded quality, scalability or wrong auxiliary number; **S4** latent or
cosmetic. "Confirmed" means reproduced with a snippet or traced to a concrete
input; "suspected" means traced by reading only.

## 1. Bugs

### 1.1 Scientific correctness (the calls themselves)

| ID | Sev | Location | Finding | Status |
|---|---|---|---|---|
| A1 | S1 | `uniref_metadata.py` lineage (`lineage_for`), consumed by `parse.get_family_genus_from_taxids_input` | The UniRef TSV lineage is leaf-inclusive (`..., Enterobacteriaceae, Escherichia, Escherichia coli[, K-12]`), while `parse` without `--taxdump` takes genus = `lineage[-1]`, family = `lineage[-2]` (the UniProt `.dat` OC convention, which ends at genus). On the documented UniRef workflow "family" is therefore the genus or species and "genus" the species or strain: two *E. coli* clusters (taxid 562 vs 83333) land in different "families" and produce a cross-family conflict / foreign call. `tests/test_uniref_metadata.py:74` asserts the leaf-inclusive form, so the two modules disagree by design. | Confirmed by trace |
| A2 | S1 | `global_functions.taxonomic_distance`; positional family check in `parse.build_assignment_outputs` | Distance is `1 - shared/max(len_a, len_b)`, so a donor lineage that is an **ancestor** of the host (a UniRef50 cluster whose LCA sits at phylum; any truncated OC line) scores 0.67 and its positional family (`Bacteria`) differs from the host's. Reproduced: host *Escherichia* six-rank lineage vs donor `[Bacteria, Pseudomonadota]` gives 0.6667 and a "foreign" family mismatch. With `--taxdump`, `divergence_rank` correctly returns `same` (it skips ranks either side lacks), but the `taxonomic_distance` column, the insertion confidence (0.45 weight) and the region features still carry the inflated value. An unresolved donor is scored as a distant one. | Confirmed |
| A3 | S2 | `classify._host_tokens` / `is_foreign_to_host` | Host relation is "shares any token longer than 3 characters" with no stop-list. Host `Francisella tularensis subsp. holarctica (strain LVS)` yields tokens `{francisella, tularensis, subsp., holarctica, strain}`, so *Bacillus subtilis subsp. subtilis* and *Salmonella enterica strain LT2* are both `host` (reproduced). Wrong `host_relation` in `.region_taxonomy.tsv`, the `region_nucleotide_bonus` never fires in `backfill_foreign_regions`, and evaluate's island identification rate is deflated. The reverse failure also exists: phage names carry the host genus (*Escherichia phage Lambda* vs an *Escherichia* host), so the prophage case the module exists for can never be called foreign. | Confirmed |
| A4 | S2 | `global_functions.tetranucleotide_zscore`, `gc_content` as called from `parse.detect_insertions_deletions` | The "host" passed for an insert's composition signals is the whole contig **including the insert**, so the insert shapes its own null (host profile, host chunk distances, host GC). `_robust_z` is leave-one-out for exactly this reason; the insert path is not. Reproduced: 5 kb insert in a 200 kb host, z = 0.07 with the insert included vs 0.52 excluded; 8 kb in 60 kb, z = -0.33 vs (length gate) `None`. The signal is systematically deflated, most on short contigs and large islands, which is where it matters. | Confirmed |
| A5 | S3 | `calibrate.pr_points` (reported by `calibrate` and `evaluate` as "PR AUPRC") | (recall, precision) points are sorted lexicographically before trapezoid integration. The PR curve is not monotone in recall, so at a repeated recall the segment is always taken from the lowest precision. `pr_points([(0.9,T),(0.8,F),(0.7,T),(0.1,F)])` gives 0.375 (reproduced); the trapezoid in threshold order is 0.417 and average precision 0.833. The area below the smallest observed recall is also dropped. | Confirmed |
| A6 | S3 | `calibrate.choose_thresholds` | `max(grid, key=f1)` returns the **lowest** threshold of an F1 tie, so `confidence_high` sits 0.01 above the highest negative with the least possible margin; and whenever the recall-target threshold is at or above it (normal for separable data) `confidence_medium` is `best_high - 0.2`, not data-derived. Reproduced: negatives 0.25/0.30, positives 0.60/0.65 gives high 0.31, medium 0.11, below every negative. | Confirmed |
| A7 | S3 | `calibrate.roc_points` | A single-class labelled set reports AUC 1.0 (all positive) or 0.0 (all negative) instead of undefined; `evaluate` prints it whenever anything is scored. | Confirmed |
| A8 | S3 | `evaluate.read_truth_normalised` | When a `truth.json` locus lacks `contig`, every locus is keyed to the contig of the **first** `.ins.tsv` row (or `''` when there are none). On a multi-contig benchmark whose first reported insertion sits on another contig, recall silently becomes 0 and every call a false positive. | Confirmed |

### 1.2 Data integrity and crashes

| ID | Sev | Location | Finding | Status |
|---|---|---|---|---|
| B1 | S1 | `download._urllib_download` (and the `curl -C -` path in `_external_downloader_cmd`) | Resume has no validator. The UniProt URLs are under the rolling `current_release` tree; a `.part` left from release N is resumed with `Range: bytes=<have>-` against release N+1, the server answers 206, and the tail of the **new** file is appended to the **old** prefix. The size check passes because `total` comes from the new `Content-Range`, so the corrupt gzip is renamed to its final name and gets a provenance sidecar. Reproduced with a local Range-capable server. No `If-Range`, ETag, `Last-Modified` or size pre-check exists, and the sidecar records nothing to validate against. | Confirmed |
| B2 | S2 | `download._download_file` | A checksum mismatch raises before `os.replace`, leaving the complete-but-wrong `.part` in place. The next run resumes it: the urllib path sends a Range equal to the file size, gets HTTP 416, retries five times with backoff and fails; the curl path re-hashes the same bytes and fails again. Only `--force` escapes, and the error does not say so. The same 416 loop follows any kill between end-of-transfer and the rename. | Confirmed |
| B3 | S2 | `screen.main` pass 2 (`SeqIO.parse(args.query, 'fasta')`), also `parse.load_query_sequences` | `align` accepts a gzipped query (`open_maybe_gzip`, and DIAMOND reads gz) but `screen` and `parse --query` open it in text mode. `screen -q asm.fasta.gz` runs the whole fast alignment and parse, then dies with `UnicodeDecodeError` once any insertion region exists; with none it dies in the final parse. | Confirmed |
| B4 | S2 | `parse._load_metadata_dat` | On a duplicate `entry_name` it prints "Terminating!" and `return 1`. `main()` then calls `len(swissprot_data)` on the integer and dies with a `TypeError` traceback (exit 1 by accident). The sibling loaders raise `MetadataError`. Reachable with a hand-concatenated `.dat`. | Confirmed |
| B5 | S2 | `classify.run_sourmash` | Two ROIs with identical sequence (two copies of one IS element, both flagged) give identical sourmash md5s; `multigather -U` names outputs by md5, detects the overwrite and exits -1, so the whole `classify` run fails. The md5-to-name dict would also keep only one name. Repeated mobile elements are the normal case. | Confirmed from sourmash 4.9.4 source |
| B6 | S2 | `classify.main` | `--sourmash_db` paths are existence-checked in the caller's cwd but passed unchanged to sourmash run with `cwd=workdir` (a temp dir); any relative DB path passes validation and fails inside sourmash after sketching. | Confirmed by trace |
| B7 | S3 | `align.build_diamond_command` | `--sensitivity fast` is treated as DIAMOND's unflagged default, but DIAMOND 2.0.12+ has a distinct, faster `--fast` mode. `screen`'s default fast pass (`--fast_sensitivity fast`) therefore runs in default mode, slower than intended, while `.align_info.json` records `fast`. The project's own roadmap specifies `diamond blastx --fast` for pass 1. | Suspected (DIAMOND not installed here) |
| B8 | S3 | `screen.main` pass 2 with `--region_padding > 0` | Hits over the padded flanks re-align the neighbouring gene fragments and are appended verbatim to the pass-1 rows; `parse` indexes every row separately and `dedupe_tiled_hits` (built for this overlap problem in `align`) is not applied, so flank genes are double counted in assigned bp and per-taxid hit counts. | Suspected |
| B9 | S3 | `screen` database validation | `screen -d mydb` with `mydb.dmnd` on disk exits "Could not locate database"; `align -d mydb` resolves the implicit suffix via `resolve_dmnd_path`. | Confirmed |
| B10 | S4 | `align._read_fasta` | `line[1:].split()[0]` on a bare `>` header raises `IndexError`; `_validate_query_fasta` accepts the file. Reachable with `--tile` (screen's default). | Confirmed |
| B11 | S4 | `align` tiling | `NamedTemporaryFile(delete=False)` is written before the `try/finally`; an `OSError` while writing tiles leaks the temp file. | Confirmed by trace |
| B12 | S4 | `global_functions.get_seq2_content_ranges_in_seq1_gaps` | `if seq1_base_coord:` / `if seq2_base_coord:` skip the `+2` end adjustment when the base is 0, so base-0 output is inconsistent with base-1 (seq2_end 12 vs 15). `parse` always passes 1-based starts; only a library caller hits it. | Confirmed |
| B13 | S4 | `report.py` | The insertion-confidence figure and caption hard-code the 0.66/0.40 bands and the composition highlight hard-codes `q <= 0.05`, while badges and the methods panel read `STAT_PARAMS`. Latent until a calibration moves them. | Confirmed by reading |
| B14 | S4 | `global_functions.fdr_label_windows` | `--composition_zthreshold` is compared against `score`, which is |z| for `robust_z` but 0..3 points for `--composition_score dias`. | Confirmed by reading |

### 1.3 Performance

| ID | Sev | Location | Finding | Status |
|---|---|---|---|---|
| P1 | S3 | `global_functions._robust_z` | Leave-one-out median and MAD recomputed from scratch per element: O(n² log n). Measured 1.2 s at n = 2000 windows, 21 s at n = 8000. With default window/step (two windows per 5 kb) a 5 Mb bacterium is 2 s, a 100 Mb assembly roughly 10 min per signal (two signals), a 1 Gb assembly about a day. The README does not restrict the tool to bacteria. A sorted array with index arithmetic makes it O(n log n). | Confirmed |
| P2 | S4 | `global_functions.overlaps_any` | Rebuilds `[m[1] for m in merged]` on every call, so the documented O(log n) bisect is O(n) per probe and the "replaced quadratic" is still quadratic with a smaller constant. | Confirmed |
| P3 | S4 | `uniprot_to_sqlite` | No index on `uniprot.entry_name`; `parse`'s temp-table JOIN scans the full table (TrEMBL scale), and the `.dat` is parsed twice (schema pass, write pass). | Confirmed by reading |

## 2. Design observations (not bugs, but decisions worth making explicit)

- **Identity conflates coverage.** `ident_protein = min(alen/rlen, 1) × identity`. A 100 % identical hit covering 60 % of its protein (a gene split at a contig edge, a truncated pseudogene) scores 60, falls below `--expected_ident 90` and is dropped from assignment. Fragmented draft assemblies lose every edge gene and the assigned-bp totals understate coverage. Coverage and identity should be separate thresholds.
- **Host is the largest winner, not the first.** `ctg_host` is the winner with the most unique bp. A donor admitted at a lower `--min_donor_identity` on a short contig can become the "host", flipping the donor/host direction of every conflict feature. Undocumented.
- **`.query.tsv numBP`** sums each HSP span including overlaps between HSPs of one taxid; only `numBP_uniq` is a union. Documented in a code comment only.
- **Ranking by hit count first.** `get_winner` sorts candidates by (hits above threshold, mean identity, mapped bp). Many short hits beat fewer long ones; this is a choice the docs do not state.
- **Truth matching.** `calibrate`/`evaluate` count any ≥1 bp overlap as a true positive with no reciprocal-overlap or one-to-one matching, so fragmented detections inflate precision and a whole-contig call matches everything on the contig. `composition_metrics` counts windows on unlabelled contigs as false positives while the other two metrics ignore unlabelled contigs. `calibrate`'s own report does not label its recall as "reported insertions only".
- **sourmash score.** `f_match` (fraction of the reference covered by the ROI) is used as the containment and tie-breaker; a 5 kb region against a 5 Mb genome scores ~0.001 while a small phage scores ~0.1–1, biasing the ranking toward small references. Query containment is the meaningful quantity.
- **Taxonomy drift.** No `merged.dmp`/`delnodes.dmp` handling, so UniRef taxids merged in a newer taxdump degrade to organism-name-only lineages.
- **Work directories.** `cluster` uses `tempfile.mkdtemp()` in the system temp dir for a 100 GB+ TrEMBL `full.dmnd` with no `--tmpdir`; `screen` forwards none of `align`'s performance knobs (`--evalue`, `--block_size`, `--index_chunks`, `--tmpdir`, `--query_cover`, `--min_identity`, `--tile_overlap`) although it is the recommended path for TrEMBL.
- **Minor.** `provenance.git_commit()` runs `git rev-parse` from the package directory, so an install beneath an unrelated checkout records that repository's commit. `screen._write_merged_sidecar` is the one sidecar not written atomically. `types.py` says "all five" evidence kinds; `EvidenceType` lists six. `cli_args` declares `expected_ident` default as `int 90` while CLI values are floats.

## 3. Gap analysis

What the documentation promises or the tool's purpose implies, against what the code verifies.

| Area | Documented or implied | Actual | Gap |
|---|---|---|---|
| UniRef workflow | "Lets UniRef90/50 be used directly"; `--taxdump` is optional for `parse` | Without `--taxdump`, family/genus are read from the wrong lineage positions (A1) and ancestor donors score as distant (A2) | UniRef without a taxdump gives false foreign calls; the docs should require `--taxdump` for UniRef, and the scoring must handle lineage depth |
| Resumable downloads | "Resumable, so an interrupted transfer continues" | No resume validation (B1); a bad `.part` is sticky (B2) | Resume is only safe within one release; a provenance sidecar with ETag/size is needed |
| Nucleotide layer (`classify`) | Names foreign DNA with no protein hit; prophage via NCBI-viruses | Token rule mislabels subspecies/strain names and all phage (A3); duplicate ROIs abort the run (B5); relative DB paths fail (B6) | The host-relation decision needs taxonomy (taxid lineage from the sourmash DB) rather than name tokens |
| Composition signals | Tetranucleotide z and GC deviation of insert vs host | Insert included in its own background (A4) | Leave-one-out host: exclude the insert span from the host profile and chunks |
| Calibration | `alienist calibrate` tunes thresholds and reports ROC/PR | AUPRC miscomputed (A5), threshold choice has no margin and a synthetic medium (A6) | Calibration numbers in `docs/*recalibration.md` may rest on a wrong AUPRC; re-derive with threshold-ordered PR and a margin-maximising tie-break |
| Scale | README: "DNA/protein sequence assembly" (no size bound) | Composition scan is quadratic (P1) | Either state the bacterial/small-genome scope or fix the estimator |
| Input formats | `align` accepts `.fasta.gz` | `screen`/`parse --query` do not (B3) | One FASTA reader (`open_maybe_gzip` + SeqIO) everywhere |
| Fast pass | `screen` fast pass "fast" | DIAMOND runs in default mode (B7) | Pass `--fast`; record what was actually run |
| Tests | 91 % coverage; property tests | No test exercises: UniRef lineage through `parse` positional family; resume against a changed upstream; a gzipped query through `screen`; duplicate ROIs in `classify`; PR-area against a known value; a multi-contig truth without `contig`; a run on a >50 Mb contig | Each finding above lacked a test; the suite tests what was built, not what the docs claim |
| Output schema | TSV column order implicit in writer code (`types.py` partially) | Unchanged since prior audit | A machine-readable schema and a version field in each TSV header would protect `report`/`classify`/`evaluate` readers |
| Benchmarks | Five-case benchmark in a home directory | Not in the repository; cached alignments noted as possibly truncated | Precision/recall claims are not reproducible from the repo |

## 4. SWOT

**Strengths**
- Clear, single-purpose pipeline with a well-separated pure core (`regions.py`, `global_functions.py`) and extensively commented rationale; two prior audits closed 23 findings and the suite is at 505 tests, 91 % coverage, with golden outputs, property tests and crash-path tests.
- Atomic writes, provenance manifests with input checksums and the effective `STAT_PARAMS`, deterministic ordering across worker counts, and a calibration mechanism with validation of its own file.
- Sound alignment-coordinate handling: minus-strand, tile-straddling, drift-free content coordinates and TSD frames all trace correctly and are tested.
- A fused, ranked foreign-region output that combines six evidence types with explicit, bounded weights rather than an opaque score.

**Weaknesses**
- Taxonomy handling is positional and depth-sensitive in exactly the path (UniRef) the docs promote (A1, A2); the nucleotide layer's host relation is a string heuristic (A3).
- The composition signal is self-diluted (A4) and the scan does not scale (P1).
- Download resume can silently corrupt a reference database (B1, B2).
- Calibration metrics are wrong or fragile (A5, A6, A7), which undermines the evidence behind the shipped thresholds.
- Identity and coverage are one number, penalising fragmented assemblies.
- Benchmarks live outside the repository; reproducibility of the published precision/recall rests on local state.

**Opportunities**
- Replace name-token host matching in `classify` with lineage comparison via the sourmash DB's taxids and the already-loaded NCBI taxdump; this also fixes the prophage case.
- Make `taxonomic_distance` rank-aware (compare only ranks both lineages define) and have `uniref_metadata` emit a rank column so `parse` never needs positional guesses.
- Leave-one-out host composition is a small change in `detect_insertions_deletions` (`host_seq[:start] + host_seq[end:]`) that should raise tetranucleotide recall on short contigs.
- An O(n log n) leave-one-out median opens the tool to eukaryotic and metagenomic assemblies.
- Record ETag/size in the download sidecar and send `If-Range`; remove the `.part` on checksum failure.
- Pass DIAMOND `--fast` and forward `align`'s performance knobs through `screen`, which is the TrEMBL path users are steered to.
- Ship the benchmark cases (or a script that regenerates them) under `tests/eval` so calibration is reproducible in CI.
- Separate coverage and identity thresholds; expose `--min_coverage`.

**Threats**
- Users of UniRef50/90 without a taxdump are getting false foreign calls today; that is the headline risk to the tool's credibility.
- A corrupted TrEMBL download (B1) costs days and is detected only when DIAMOND or the SQLite build fails, if at all.
- UniProt and NCBI taxonomy change names and ranks (the `domain`/`superkingdom` normalisation already exists for one such change); positional lineage logic will keep breaking as they do.
- sourmash CLI output formats and `-U` semantics are version-dependent; `classify` parses them with no version check.
- CI runs only on pull requests and never on macOS; the spawn path is unverified between releases.

## 5. Suggested order of work

1. A1 + A2 (UniRef lineage and rank-aware distance), with a test that runs a UniRef TSV through `parse` positional family and through `taxonomic_distance` with an ancestor donor.
2. B1 + B2 (download resume validation, remove `.part` on checksum failure).
3. A3 (classify host relation by taxonomy), B5, B6.
4. A4 (leave-one-out host composition) and P1 (O(n log n) robust z); re-run the calibration benchmark afterwards since both move the composition signal.
5. A5–A7 (calibration metrics), then re-derive `_calibration.json` and update the recalibration docs.
6. B3, B4, B7, B9, B10, B8; the S4 items as drive-bys.

## 6. Remediation record (2026-10-28, branch `fix/audit-2026-10-28`)

Six commits, in the order of section 5, each with a failing-then-passing test and
`ruff` clean. Suite after the last commit: 538 passed, 18 skipped (DIAMOND and
sourmash absent on the build host). Goldens are byte-identical except where A4
moves `host_gc`/`gc_deviation` in `.ins.tsv` (regenerated, reviewed line by line).

| Step | Findings | What changed |
|---|---|---|
| 1 | A1, A2 | `uniref_metadata` writes an OC-style lineage (cut at the species) plus rank-resolved `family`/`genus` columns; `parse` reads them (`rank_family`/`rank_genus`) and `families_differ` never counts an unresolved placeholder as a mismatch; `taxonomic_distance` returns `None` for ancestor/descendant or empty lineages. |
| 2 | B1, B2 | `download` records the upstream identity in `<file>.part.json`, validates a resume against a HEAD of the upstream (and sends `If-Range`), treats a complete partial as done, restarts on 416, removes a partial that fails its checksum; `curl --retry 5`. |
| 3 | A3, B5, B6 | `classify` compares genus (stop-listed, accession-free), calls every viral match foreign, leaves unrecognisable names blank; identical ROI sequences sketched once; `--sourmash_db` made absolute. |
| 4 | A4, P1 | Insert composition measured against the contig with the insert excised; `_robust_z` is O(n log n) with bit-identical output (0.1 s at 40,000 windows). |
| 5 | A5, A6, A7, A8 | Step-wise average precision in threshold order; `confidence_high` at the middle of the max-F1 plateau and a data-derived medium cut; AUC `None` on one class; `evaluate` refuses a contig-less truth on a multi-contig case. |
| 6 | B3, B4, B7, B8, B9, B10, B11, B12, B13, B14, P2, P3 | gz query in `screen`/`parse`; `.dat` duplicate raises `MetadataError`; DIAMOND `--fast`; pass-2 flank duplicates dropped; `.dmnd` suffix resolved in `screen`; empty header reported; tiling temp file cleaned; base-0 frame fixed; report reads calibrated thresholds; DIAS threshold units; `overlaps_any` takes precomputed ends; `entry_name` index. |

Not done here, deliberately: re-deriving `_calibration.json` (A6 changes how thresholds
are chosen and A4 moves the composition signal; both call for a re-run of
`calibrate` on the benchmark, which is not in the repository), and the design
observations of section 2 (coverage/identity split, host choice, truth matching),
which are decisions for the maintainer rather than fixes.
