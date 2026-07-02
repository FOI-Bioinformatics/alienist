# Changelog

All notable changes to Alienist are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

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
