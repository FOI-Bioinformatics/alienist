# Code-quality audit, bug hunt and gap analysis: plan (2026-10-12)

Scope: the `alienist` package at main (1.7.3 + unreleased mypy and macOS
threading changes). This plan is for a review pass that has not yet started; it
records the measured baseline, the areas where defects are most likely, and the
order of work. Earlier audits (2026-06-22, 2026-08-17, 2026-08-28) were each
followed by a remediation release, so this pass concentrates on what those left
untouched and on verifying that the remediations hold.

## 1. Baseline (measured on this machine, 2026-10-12)

| Check | Result |
|---|---|
| Test suite | 413 passed, 6 skipped (real-data tests, opt-in) in 55 s |
| Coverage | 87% overall |
| ruff (F, B, ARG) | clean |
| mypy | clean, 21 files |
| McCabe > 15 | 9 functions |
| Broad `except` | 1 (download retry, annotated) |
| TODO/FIXME | none |
| Open GitHub issues / PRs | none |
| Package size | 8164 lines over 21 modules; `parse.py` 2109, `global_functions.py` 1057 |

Lowest-covered modules: `download.py` 52%, `calibrate.py` 71%, `evaluate.py`
77%, `cluster.py` 78%. The uncovered code in `download.py` is the `--build`
orchestration and the curl/wget/HTTP-range download paths, which are the only
code paths a new user runs first.

Most complex functions: `parse.main` (75), `screen.main` and `calibrate.main`
(about 40), `detect_insertions_deletions` (31), `build_assignment_outputs` (23),
`computeOvlpRanges_wIdxs` (21), `parse_diamond_hits` (18).

The lint gate deliberately excludes style rules, so the baseline says nothing
about dead code paths, duplicated logic, or docstring drift. Those need reading.

## 2. Where defects are likely

Ranked by expected yield per hour. Each item names the question to answer, not
a presumed bug.

### 2.1 Coordinate and frame arithmetic in `parse.py`
`detect_insertions_deletions`, `computeOvlpRanges_wIdxs`, `_winner_ranges` and
the TSD/codon-bias helpers all convert between protein-alignment columns,
content coordinates and MSA coordinates, on both strands. Past audits found
coordinate drift here twice. Questions: are half-open vs closed intervals used
consistently across callers; does every minus-strand branch mirror its plus
branch; is the `--tile` remap idempotent at tile boundaries (an insertion that
straddles two tiles); what happens when a contig has exactly one hit, or hits
only on the minus strand.

### 2.2 Numerical edge cases in `global_functions.py`
Robust z (MAD = 0), Benjamini-Hochberg with ties and with a single window, the
tetranucleotide length gate, `insertion_confidence` when every signal is missing
(division by a renormalised weight sum of zero), GC deviation on a contig of
ambiguous bases (N-runs), and codon-bias on an insert shorter than one codon.
Property-style tests (hypothesis, or a hand-rolled generator in `_synth.py`)
would cover more than the current example-based ones.

### 2.3 `screen.py` orchestration
Two `align` + `parse` passes with option forwarding derived from `cli_args.py`.
Questions: does the sensitive pass inherit `--min_donor_identity` and the
taxdump; what happens when the fast pass emits zero ROIs (does the second pass
run, is the merged output still complete); are intermediate files from a failed
first pass left in a state that a rerun misreads; does `--parse_threads` reach
both parse invocations.

### 2.4 Metadata loaders (`_load_metadata_sql/dat/tsv`, `uniprot_to_sqlite.py`)
The SQL loader builds an `IN (...)` list from subject IDs; the comment in
`parse.main` already wonders whether it truncates. SQLite's default variable
limit is 32766 on current builds and 999 on older ones. Confirm chunking exists
and is tested at the boundary. Check TSV loader behaviour on quoted fields,
embedded tabs, and missing lineage columns. Check `--do_not_split_id` against a
header with more than two `|`.

### 2.5 Input validation at the CLI boundary
29 `type=int`/`type=float` options with no range checks visible in the
declarations. Negative `--threads`, `--tile 0`, `--expected_ident 150`,
`--composition_fdr 0` or `> 1`, `--lca_margin < 0`. `test_robustness.py` covers
some; enumerate which are unguarded and whether a bad value fails early or
produces plausible-looking wrong output.

### 2.6 Provenance and resumability
`run_info.json` records SHA-256 of inputs and the DIAMOND version via the
`.align_info.json` sidecar. Questions: what is recorded when the sidecar is
absent or stale (alignment regenerated, sidecar not); does `download`'s resume
path verify a completed `.part` against a checksum or only against size; are
partially-written outputs from an interrupted `parse` distinguishable from
complete ones (no atomic rename pattern seen in `parse.py` output writes).

### 2.7 Process model
Fork on Linux, spawn on macOS, context via pool initializer. Questions: worker
exceptions, are they surfaced with the contig name or swallowed into a generic
pool error; `KeyboardInterrupt` during the pool leaves orphan workers; a
`ParseContext` that fails to pickle (e.g. an sqlite connection captured by
accident) only fails on macOS and only at `--threads > 1`, so the CI macOS job
with default threads would not catch it.

### 2.8 Report and classify (lower priority)
`report.py` at 95% is well covered, but HTML escaping of organism names and
contig IDs taken from user FASTA headers should be checked (a `<` in a header).
`classify.py` shells out to sourmash; check argument quoting on paths with
spaces and behaviour when sourmash returns zero matches.

## 3. Gap analysis

Gaps between what the documentation claims and what is verified, and between
what the tool is for and what it checks.

### 3.1 Test gaps
- No property-based tests; all numerical tests are example-based.
- The real-data suite is opt-in and was last reported passing at 1.7.3. It is
  the only end-to-end check with DIAMOND on real Swiss-Prot; run it in this
  audit and record the result.
- The five-case benchmark in `~/alienist_bench/cases` is the only
  precision/recall evidence. Cached alignments there may be truncated (see
  memory note); regenerate before use. No benchmark covers a multi-contig draft
  assembly with contig-edge islands, or a genome with no foreign DNA at all
  beyond the synthetic negative control.
- No test drives `download --build` end to end, even with a mocked HTTP server.
- Golden fixtures were last regenerated 2026-08-28; verify they are byte-stable
  against main before relying on them to detect regressions in this pass.
- CI: GitHub Actions has been billing-blocked since 2026-08-28. Until it is
  restored, the Docker matrix in the memory note is the substitute and should be
  run once at the end of this pass.

### 3.2 Documentation gaps
- README and `docs/usage.md` versus the actual argparse surface: a first
  regex pass could not match flags declared through the `cli_args.py` tuples,
  so the comparison must be done by running each subcommand's `--help` and
  diffing against the documented flags. Record undocumented flags and
  documented flags that no longer exist.
- CLAUDE.md states that `screen` forwards "an explicit subset" of parse options;
  list the subset and confirm the omissions are intended.
- Confidence score semantics: the docs say the score is an evidence index, not
  a probability. Check that `report.py` labels and the summary text do not
  present it as a probability.

### 3.3 Design gaps (candidates, not commitments)
- Output writes are not atomic. A crash mid-write leaves a truncated TSV that a
  downstream `report` or `classify` reads as complete.
- `parse.main` at McCabe 75 is the single hardest function to review. The
  2026-08-28 pass decomposed part of it; the remaining body is still the
  orchestration of roughly eight stages. A further split into named stage
  functions would make the next audit cheaper and is output-neutral by
  construction if guarded by the golden suite.
- `STAT_PARAMS` has 26 calibratable values. There is no check that a shipped
  `_calibration.json` contains only known keys or that weights sum sensibly.
- No machine-readable schema for the TSV outputs; column order is implicit in
  writer code and asserted by name in tests.

## 4. Method and order of work

Work in small, independently mergeable PRs. Each finding gets a failing test
before a fix. No behaviour change without the golden suite passing
byte-identically, or with the golden change explained in the PR.

1. **Verify the baseline holds** (half a day). Run the golden suite, the
   Docker Python matrix, and the opt-in real-data suite. Regenerate the
   benchmark alignments. Record results in this document.
2. **Static sweep** (half a day). Run ruff with the full rule set once,
   advisory only, and triage: keep findings in the F/B/ARG/PLR/SIM/RET/PIE
   families that indicate logic defects; discard pure style. Run `vulture` for
   dead code. Run `--help` for every subcommand and diff against the docs.
3. **Targeted reading** (two to three days), in the order of section 2. For
   each area, write the edge-case tests first; a passing test closes the
   question, a failing one becomes a finding. Keep a findings table
   (file:line, symptom, severity, test name) in this document.
4. **Fix** confirmed findings, one PR per area, smallest first.
5. **Gap closure** chosen from section 3 by yield: atomic output writes and
   CLI range validation are cheap and prevent silent wrong output;
   property tests for the statistics come next; the `parse.main` split is last
   and only if time allows.
6. **Re-measure** and update section 1. Promote the Unreleased changelog
   entries and decide on 1.7.4 versus 1.8.0 by whether any output changed.

Independent reviews are worth the cost here: the 2026-08-28 note records that a
self-reviewed remediation release introduced regressions. Each fix PR in step 4
should be reviewed by an agent that did not write it, given the diff and the
tests but not the author's conclusion.

## 5. Severity scale for findings

- **S1** wrong output with no error: wrong coordinates, wrong organism, missed
  or spurious foreign call. Blocks release.
- **S2** crash or refused input on valid data, or silent fallback that changes
  results (e.g. a flag ignored). Fix before release.
- **S3** misleading documentation, unclear error, missing validation on
  invalid input. Fix when touching the area.
- **S4** maintainability only. Record, do not block.

## 6. Findings

Confirmed by reading and by a failing test before each fix. "PR" is the
remediation pull request; every fix PR is output-neutral (golden fixtures
byte-identical) unless the Status says otherwise.

| ID | Sev | Location | Symptom | Test | Status |
|---|---|---|---|---|---|
| F1 | S2 | `global_functions.composition_anomalies`; `cli_args` | `--composition_step 0` raised a bare `ValueError` from `range()`, a negative step an `IndexError`; no numeric option was range-checked | `test_robustness.py::test_numeric_option_out_of_range_is_rejected_at_the_command_line` (31 cases) | fixed, PR #58 |
| F2 | S2 | `parse --threads`, `screen --parse_threads` | `0` or negative silently ran sequentially | same | fixed, PR #58 |
| F3 | S2 | `parse._load_metadata_tsv` | short row raised an uncaught `IndexError` when `id` was not the first column | `test_parse_engine.py::test_load_metadata_tsv_short_rows_are_skipped_when_id_is_not_first` | fixed, PR #60 |
| F4 | S2 | `global_functions.insertion_confidence` | `ZeroDivisionError` on an all-zero weight set or a zero saturate | `test_global_functions.py::test_insertion_confidence_zero_weights_do_not_divide_by_zero` | fixed, PR #59 |
| F5 | S2 | `global_functions._load_calibration` | unknown keys dropped silently, NaN/Inf accepted, non-object JSON raised `AttributeError` at import, no threshold/weight sanity check | `test_calibration_loader_*` (5 tests), `test_validate_calibration_*` | fixed, PR #59 |
| F6 | S2 | `screen` fast-pass parse | received none of the forwarded options, so the sensitive pass was aimed at regions chosen with parse's defaults | `test_screen_args.py::test_pass1_parse_forwards_the_region_deciding_options` | fixed, PR #63 (behaviour change for non-default `--expected_ident`/`--min_donor_identity`/`--min_ins_del_size`) |
| F7 | S3 | `screen.main` | work directory removed only after success; `--keep_intermediate` ignored on failure; unextractable regions skipped silently | `test_failed_run_removes_the_workdir_unless_kept`, `test_regions_that_cannot_be_extracted_are_warned_about` | fixed, PR #63 |
| F8 | S3 | `parse` outputs, `align`/`download` sidecars, `screen` merged alignment | written in place; a crash left a truncated file read as complete | `test_failure_paths.py::test_parse_crash_mid_write_leaves_no_truncated_output` | fixed, PR #61 |
| F9 | S3 | `parse` worker pool | worker exception re-raised without the contig; no Ctrl-C handling | `test_sequential_parse_failure_names_the_contig` and 3 unit tests | fixed, PR #62 |
| F10 | S3 | `parse` run_info, `screen` | stale/missing `.align_info.json` recorded as this run's provenance or as `null` without comment; `screen` run_info always `null` | `test_run_info_flags_a_stale_alignment_sidecar`, `test_screen_writes_a_provenance_sidecar_for_the_merged_alignment` | fixed, PR #64 |
| F11 | S3 | `gc_content` caller, `tetranucleotide_zscore` | all-N insert scored `0 - host_gc`; tetra MAD of zero returned 0 for any insert | `test_tetra_zscore_scores_an_atypical_insert_on_a_mostly_uniform_host` | fixed, PR #59 (goldens and a controlled benchmark re-parse unchanged) |
| F12 | S3 | `download._download_file` | existing file skipped without any check; `--build`, retry, restart, truncation, `--force`, extraction untested (52% coverage) | 17 new tests in `test_download.py` | fixed, PR #65 (coverage 95%) |
| F13 | S3 | `report` figures | Plotly hover text, category/tick labels and hover data unescaped; page source hides it (`<` exported as `\u003c`) | `test_report.py::test_plotly_hover_text_and_tick_labels_are_escaped` (inspects traces; fails before the fix) | fixed, PR #66 |
| F14 | S3 | `docs/usage.md`, `README.md` | 34 options undocumented; parse "forks" wording wrong on macOS; `linux_only` marker listed but absent, `slow` missing | `test_cli.py::test_every_cli_flag_is_documented` | fixed, PR #67 |
| F15 | S4 | `parse._load_metadata_sql` | connection not closed on exception | `test_load_metadata_sql_closes_the_connection_on_a_broken_database` | fixed, PR #60 |
| F16 | S4 | `parse.main` | duplicate output-directory creation; `+'/'+` path joins | covered by goldens | fixed, PR #61 |
| F17 | S3 | `tests/_synth.random_dna` | base choice keyed on the low bit of a power-of-two LCG after two steps: parity constant, so every "random" sequence was two-letter (A/G or C/T). Chance direct repeats in that alphabet put spurious 3 bp target-site duplications, and the region TSD bonus, into five golden fixtures (confidence 0.9333 where 0.8333 is the TSD-free value) | goldens regenerated; planted-TSD fixture unchanged | fixed, PR #68 |
| F18 | S3 | DIAMOND-gated tests | `diamond blastx` with default threads and no subprocess timeout; under host load it stalled in its thread join twice, hanging the suite until killed | run with `--timeout=240` (pytest-timeout) | fixed, PR #70 (`--threads 2` in the gated tests, `timeout = 600` in pyproject) |
| F19 | S3 | `global_functions.flanking_direct_repeat` | a 3 bp direct repeat counts as a TSD (`min_len=3`); in four-letter DNA that occurs by chance in roughly 1 of 64 flank pairs, and it carries a confidence bonus (F17 shows the effect on two-letter sequences). Measured on the benchmark genomes (380,000 random spans): 3 bp by chance in 1 of 39, 4 bp in 1 of 116, 5 bp in 1 of 379; two of the 40 benchmark insertions (both native) carried a chance 3 or 4 bp repeat, the one true insertion none | `test_coordinate_frames.py::test_short_direct_repeat_is_reported_but_not_region_evidence` | fixed, PR #76 (`tsd_min_length` = 5, calibratable; the repeat length is still reported in `.ins.tsv`) |
| F20 | S4 | `screen.build_parser` | two unreachable lines after `return` (vulture, 100%) | none | fixed, PR #69 |
| F21 | S2 | `global_functions._robust_z` / `_robust_location_scale` | identical values gave non-zero z: with the MAD at zero the standard-deviation fallback amplified last-bit rounding of the mean (four copies of 699051.512...) into a scale of about 1e-10 and z-scores of order 1. Reachable on low-complexity composition windows | `test_properties.py::test_robust_z_is_finite_and_zero_on_constant_input` (hypothesis, found it), `test_robust_z_is_exactly_zero_on_identical_values_despite_rounding` | fixed, PR #70 (based on #59) |

Closed without change (the exploration answered the audit's question):
- SQLite metadata loader: a temp table + JOIN, so no `IN (...)` variable limit (section 2.4).
- sourmash: list-argument invocation; zero matches and non-zero exits handled (section 2.8).
- Minus-strand and tile-straddling coordinates: covered by `test_parse_engine`, the goldens and `test_pipeline` (section 2.1).
- `composition_config_sweep` (evaluate) and `tetranucleotide_deviation` are unreferenced by the package but are a documented research helper and a tested public function; kept.
- The full-rule ruff sweep (logic families only) reported 69 items, all style-class (`dict()` calls, comprehension forms, `zip` strictness); none changed behaviour and none were adopted.
- Property-based tests (step 11) were written (`tests/test_properties.py`, PR #70); the first run found F21.

## 7. Remediation record (2026-10-12, re-measured 2026-10-19)

All thirteen PRs (#58 to #69, and #71 replacing #70, which GitHub closed when its
base branch was merged) were merged into `main` on 2026-10-19, each after its CI
jobs passed on the branch head merged with the then-current `main`. Merging the
changelog by keeping both sides left the Unreleased section mis-grouped, and the
full suite on the merged `main` failed once in the new property test (F22 below);
both were fixed in PR #72.

| Check | Before (2026-10-12) | After (merged `main`, 2026-10-19) |
|---|---|---|
| Tests | 413 passed, 6 skipped in 55 s | 511 passed, 6 skipped in 37 s (89 s under coverage) |
| Coverage | 87% overall | 91% overall |
| Coverage, `download.py` | 52% | 96% |
| ruff (F, B, ARG) / mypy | clean | clean, 21 files |
| McCabe > 15 | 9 functions; `parse.main` 75 | 9 functions; `parse.main` 79 (worker-error wrapping and provenance status added to it) |
| Broad `except` | 1 (download retry, annotated) | 2 (the same, plus the per-contig wrapper that re-raises as `ContigAssignmentError`) |
| Package size | 8164 lines, `parse.py` 2109 | 8586 lines, `parse.py` 2172, `global_functions.py` 1195 |
| Goldens | byte-identical | byte-identical after the F17 regeneration (PR #68); 16 passed |
| Real-data suite (`ALIENIST_REALDATA=1`, benchmark Swiss-Prot) | 5 passed, 1 skipped (no taxdump) | 5 passed, 1 skipped |
| Docker Linux matrix (3.10, 3.12; no DIAMOND in the container) | 401 passed, 18 skipped | 499 passed, 18 skipped on both |
| Controlled benchmark re-parse (3 cases, main vs F11 branch) | 12 of 12 output files identical | not repeated after merge (F11 goldens unchanged) |

| ID | Sev | Where | Symptom | Test | Status |
|---|---|---|---|---|---|
| F22 | S4 | `global_functions._robust_location_scale` | on a spread-free input whose `sum/n` rounds (three copies of 3.58e-239), the fallback reported the rounded mean as the location, so it was not one of the values; z-scores were already zero there, so no output changed | `test_properties.py::test_robust_location_scale_is_finite_and_non_negative` (hypothesis, found it after CI had passed), `test_robust_location_scale_keeps_the_exact_location_on_identical_values` | fixed, PR #72 |
| F23 | S4 | `global_functions._robust_z` / `_robust_location_scale` | a MAD scale of about 1e-311 (two values a subnormal apart) or a 1e308 deviation over a small scale made the z-score overflow to `inf`; unreachable on GC fractions, so no output changed | `test_properties.py::test_robust_z_is_finite_and_zero_on_constant_input` (hypothesis, found it), `test_robust_z_is_finite_on_a_subnormal_spread_and_a_huge_deviation` | fixed, PR #74 |

Still open: nothing. F19 was closed after the 1.8.0 release (PR #76) with a
measured chance rate rather than a recalibration, since no labelled benchmark
region carries a repeat. The rest of the `parse.main` split (section 3.3) was done after
the 1.8.0 release: `main` is now a 150-line orchestrator over named stage
functions, McCabe 79 to 16, verified output-neutral on the goldens, on the real
example at one and two threads, and in the Linux container.

Release: F6 changes `screen` output for users who set the three forwarded
options, F21 changes robust z-scores only on windows with identical values, and
F17 changes test fixtures only. Under the plan's rule that is a minor version,
released as 1.8.0 on 2026-10-19.
