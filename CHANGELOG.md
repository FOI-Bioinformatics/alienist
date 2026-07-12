# Changelog

All notable changes to Alienist are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

Internal maintenance only; the command-line interface and analysis results are
unchanged.

### Added
- In-process unit tests for the `parse` classification engine
  (`tests/test_parse_engine.py`), covering organism assignment (`get_winner`),
  foreign-insertion detection, and the error return codes.
- A test-coverage floor in continuous integration (`pytest-cov`,
  `--cov-fail-under=55`); `parse.py` coverage rose from 0% to about 72% and the
  package total from 39% to about 59%.

### Changed
- `parse` is now an importable module with a `main(argv)` entry point rather than
  a script that runs at import. Command-line behaviour is unchanged
  (`alienist parse` and `python -m alienist.parse` work as before); the change
  allows the engine to be exercised in-process.
- Consolidated duplicated helpers into `global_functions`: a single TSV reader
  (`read_tsv`), coordinate parser (`parse_coords`), and gzip-aware file opener
  (`open_maybe_gzip`), replacing per-module copies in `report`, `calibrate`,
  `evaluate`, and `parse`.
- Split the `get_winner` organism-selection routine into two named helpers
  (`_collect_candidate_hits`, `_winner_ranges`) for readability.

### Removed
- Dead code in `get_winner` (three unused accumulators) and the unused
  `resolved_rank` parameter of `assignment_confidence`.
- Legacy block-terminator comment markers (`#/`, `##/`, `###/`) throughout the
  package, and developer-note markers (`IDE-print`, `IDE-CHECK`, `NTS`).

### Fixed
- Narrowed the remaining broad `except` clauses (`uniprot_to_sqlite`) and removed
  a redundant local gzip-open helper in `parse`.

## [1.1.0] - 2026-07-02

### Added
- `alienist download` command to fetch the reference databases the pipeline
  uses (`swissprot`, `trembl`, `uniref90`, `uniref50`, `taxdump`, `gtdb`,
  `ncbi-viruses`). Downloads are resumable (curl/wget when present, otherwise a
  pure-Python HTTP Range fallback) and written to a `.part` sidecar renamed only
  on completion. `--build` also produces the ready-to-use database (DIAMOND
  `.dmnd` + SQLite `.sql`, UniRef TSV metadata with an auto-fetched taxdump, or
  an extracted taxdump); without it the raw files are fetched and the next
  command is printed.
- `docs/usage.md`: a deeper usage guide covering the two-pass `screen` workflow,
  reduced fast-pass databases, rank-aware `--taxdump` foreign grading, the
  compositional anomaly scan, the nucleotide `classify` layer, calibration and
  evaluation, and the HTML report.

### Changed
- Refreshed `README.md` to document all commands, add a database-download
  section, and correct the outputs table (the `calls.tsv` row was still labelled
  "to be implemented"; INS/DEL calls are emitted).
- Refactored `uniprot_to_sqlite` into the standard `main(argv)` entry-point used
  by the other submodules, so it is importable and testable. Behaviour is
  unchanged; `alienist metadata` continues to invoke it.

### Fixed
- Removed two `.DS_Store` files that had been committed under `docs/`, and added
  `.DS_Store` to `.gitignore`.

## [1.0.0] - 2026-06

### Changed
- Renamed the project from ProPol to Alienist; the `alienist` command and the
  `alienist` Python package replace the former names, with no backward-compatible
  aliases retained.
