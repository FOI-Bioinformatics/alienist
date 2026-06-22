# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

ProPol (Protein Police) is a bioinformatics tool that determines the organism(s) present in a DNA/protein sequence assembly and detects foreign insertions. It works by aligning query sequences against UniProt protein databases using DIAMOND, then classifying organisms and identifying contamination or inserted sequences.

## Installation

```bash
# Dependencies (via conda/mamba)
mamba create -n propol diamond biopython

# Install package
pip install .
```

## CLI Usage

The `propol` command dispatches to submodules via subprocess:

```bash
propol build           # Build DIAMOND database from UniProt FASTA
propol metadata        # Build SQLite metadata database from UniProt .dat
propol uniref_metadata # Build TSV metadata from a UniRef FASTA (resolves lineage
                       # from an NCBI taxdump). Lets UniRef90/50 be used directly
propol cluster         # Build a reduced "representative" DIAMOND database
                       # (clustering) for use as the fast-pass database of "screen"
propol align     # Run DIAMOND blastx alignment
propol parse     # Classify organisms and detect foreign sequences
propol report    # Render a self-contained HTML/Plotly report from a parse output dir
                 # (requires the optional "report" extra: pip install "propol[report]")
propol screen    # Two-pass workflow: fast align over the whole assembly (optionally
                 # against a reduced --fast_database), then a sensitive re-alignment
                 # restricted to unidentified insertion regions (much faster against
                 # large databases like TrEMBL)
```

## Architecture

**Subprocess-based pipeline**: The main entry point (`propol/propol.py`) dispatches to submodules by running them as modules (`python -m propol.<submodule>`) via `subprocess.run()`, checking return codes so failures propagate. Each submodule exposes a `main()` and runs standalone.

**Pipeline flow**: `build` -> `metadata` (optional) -> `align` -> `parse`, or
`build` -> `metadata` -> `screen` (which orchestrates a tiered two-pass `align`
+ `parse` internally for speed against large databases).

**Key modules**:
- `parse.py` (~1300 lines) - Core analysis engine. Performs iterative organism assignment, overlap computation, insertion/deletion detection, and conflict analysis. This is where most logic lives.
- `uniprot_to_sqlite.py` - Converts UniProt .dat metadata to SQLite for faster lookups.
- `global_functions.py` - Shared utilities (file reading, organism name parsing).

**Performance notes**: `parse` streams the DIAMOND file twice (collect subject IDs,
then parse) rather than buffering it, so the large gapped sequences are not held in
two copies. `--threads > 1` uses fork-based multiprocessing (Linux-first); where fork
is unavailable (Windows, unreliable on macOS) it falls back to sequential processing.

**Data flow in parse.py**:
1. Parse DIAMOND alignment output into `diamond_idx_hits` dict
2. Load UniProt metadata (from .dat or .sql) into `swissprot_data`
3. Group alignments by contig (`ctg_diamond_idxs`)
4. Iteratively assign organisms via `get_winner()` best-hit selection (also reports
   an LCA over organisms that tie within `--lca_margin`, exposing taxonomic ambiguity)
5. Compute overlap ranges to detect organism conflicts
6. Detect insertions/deletions through alignment gap analysis
7. Score each identified insertion (`.ins.tsv` `confidence`/`call` columns) by
   combining taxonomic distance, compositional deviation (GC + tetranucleotide), and
   identification quality (identity + donor coverage)

**Database flexibility**: Supports raw UniProt `.dat.gz`, pre-built SQLite (`.sql`), and generic TSV metadata (`--metadata_format tsv`). For custom (non-UniProt) databases whose sequence headers contain `|` characters, use the `--do_not_split_id` flag to skip UniProt-style entry-name splitting.

**UniRef option**: UniRef (UniRef100/90/50) is pre-clustered UniProt and a ready-made
reduced database for the fast pass of `screen` (an alternative to running `cluster`
on TrEMBL). UniRef ships FASTA/XML rather than `.dat`, so `uniref_metadata` converts
a UniRef FASTA into the TSV metadata `parse` accepts. UniRef taxonomy is the cluster's
common (LCA) taxon, so genus/family labels reflect that rank -- UniRef90 stays
specific, UniRef50 is coarser.

## External Dependencies

- **DIAMOND** - External binary for fast protein alignment (must be on PATH)
- **BioPython** - SwissProt and SeqIO parsing
- **SQLite3** - Metadata database (stdlib)

## Outputs (parse / screen)

Per run, written to `<output>/<basename>.*`:
- `.query.tsv` - per-contig organism assignments (incl. `lca`, `num_tied_candidates`)
- `.ins.tsv` - identified foreign insertions with GC/tetranucleotide deviation and a `confidence`/`call`
- `.query_conflicts.tsv` - contigs assigned to more than one family/genus
- `.calls.tsv` - INS/DEL calls (short/large) sorted by coordinate
- `.calls_overview.tsv` - call counts
- `.summary.txt` - human-readable run summary (dominant organisms, conflicts, ranked foreign insertions)
- `.run_info.json` - provenance manifest (version, command, inputs, parameters, counts)
- `.ins_regions.tsv` - only with `--emit_ins_regions` (ROIs for the two-pass `screen`)

## Testing

A pytest suite lives in `tests/` and runs without DIAMOND (it uses pure-function
unit tests, CLI exit-code checks, and a synthetic DIAMOND+TSV fixture that
exercises foreign-insertion detection end to end). Run with `python -m pytest`.
CI (`.github/workflows/ci.yml`) runs it on Python 3.10-3.12.

Full-pipeline validation still uses `example_data/query.fasta` (synthetic
insertions), which requires a built UniProt DIAMOND database.
