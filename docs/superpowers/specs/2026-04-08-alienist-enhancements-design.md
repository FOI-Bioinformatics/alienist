# Alienist Enhancements: Generic Metadata, Tunable Alignment, GC Content Analysis

**Date:** 2026-04-08
**Status:** Approved

## Context

Alienist's foreign sequence detection is currently coupled to SwissProt as the only metadata source, uses an exhaustive alignment strategy that scales poorly with larger databases, and provides no compositional evidence (GC content) for foreign origin. These three enhancements address the most impactful limitations identified in the audit.

## Feature 1: Generic TSV Metadata Loader

### Problem

The metadata pipeline only supports UniProt `.dat` format (via BioPython's `SwissProt.parse()`) or a SQLite database built from it. Users who want to search against NCBI RefSeq, custom protein collections, or larger UniProt subsets cannot use Alienist without reformatting their data into UniProt `.dat` format.

### Design

Add a TSV-based metadata loading path alongside the existing UniProt paths.

**New CLI arguments in `parse.py`:**
- `--metadata_format`: choices `auto`, `uniprot_dat`, `uniprot_sql`, `tsv` (default: `auto`)
  - `auto` detects format by file extension: `.sql` -> `uniprot_sql`, `.dat`/`.dat.gz` -> `uniprot_dat`, `.tsv`/`.txt` -> `tsv`

**TSV format specification:**

Tab-separated, with header row. Required columns:
```
id	taxonomy_id	organism	organism_classification	sequence_length
AMPC_ECOLI	562	Escherichia coli	Bacteria;Proteobacteria;Gammaproteobacteria;Enterobacterales	377
```

- `id`: Must match sequence headers in the DIAMOND FASTA (after `--do_not_split_id` processing)
- `taxonomy_id`: NCBI taxonomy ID (integer)
- `organism`: Full organism name
- `organism_classification`: Semicolon-separated lineage, ordered from root to leaf
- `sequence_length`: Protein length in amino acids (integer)

**Implementation location:** New loading branch in `parse.py` lines ~107-260, within the existing format-detection logic. The TSV loader reads the file line-by-line, filters to only IDs present in the DIAMOND output (same pre-filtering strategy as existing paths), and populates `swissprot_data` dict with the same structure.

**What stays unchanged:**
- Existing UniProt `.dat` and `.sql` paths remain functional
- `build.py` is already format-agnostic (wraps `diamond makedb` on any FASTA)
- `metadata.py` is not modified (it remains a UniProt-specific convenience wrapper)
- All downstream logic (organism assignment, insertion detection, conflict detection) works identically since it only depends on the 5 required metadata fields

### Files modified
- `alienist/parse.py`: Add `--metadata_format` argparse argument, add TSV loading branch

## Feature 2: Tunable max-target-seqs

### Problem

`align.py` passes `--max-target-seqs 999999999` to DIAMOND, requesting all hits. This generates enormous output files and high memory usage, especially with larger databases. For organism assignment, 25 hits per query region is sufficient.

### Design

**New CLI argument in `align.py`:**
- `--max_target_seqs`: integer, default 25
- Value of 0 maps to 999999999 (exhaustive search, backward-compatible behavior)

The default of 25 is justified because:
- The iterative winner algorithm selects organisms by counting distinct high-identity protein hits per coordinate range
- 25 top hits per query region provides enough candidates for multi-organism assignment
- The contig-indexed insertion search (already implemented) efficiently finds insertion matches among same-contig hits

### Files modified
- `alienist/align.py`: Change `--max-target-seqs` from hardcoded 999999999 to parameterized value

## Feature 3: GC Content Analysis

### Problem

Detected insertions have no compositional evidence of foreign origin. GC content deviation between an insertion and its host contig is a database-independent signal of lateral transfer or engineering.

### Design

**New CLI argument in `parse.py`:**
- `--query`: Path to the original query FASTA file (optional)

**When `--query` is provided:**
1. Load FASTA sequences into a dict keyed by sequence ID using `Bio.SeqIO` (already imported at line 12)
2. After insertion detection (~line 895), for each large insertion (`INS_large` and `INS_large_identified`):
   - Extract the insertion nucleotide sequence using stored coordinates (`ins_range[1]['seq1_start']`, `ins_range[1]['seq1_end']`) and the contig name (`diamond_entry['qname']`)
   - Compute `insertion_gc`: (G+C count) / (total bases) of the insertion region
   - Compute `host_gc`: GC fraction of the entire host contig
   - Compute `gc_deviation`: `insertion_gc - host_gc`
3. Store these three values in the insertion data dicts
4. Add three columns to `.ins.tsv` output: `insertion_gc`, `host_gc`, `gc_deviation`

**When `--query` is not provided:**
- GC columns are written as empty strings in the output (graceful degradation)
- No error or warning — GC analysis is optional

**GC calculation function:** A simple helper added to `global_functions.py`:
```python
def gc_content(sequence):
    seq = str(sequence).upper()
    gc = seq.count('G') + seq.count('C')
    total = len(seq) - seq.count('N')
    if total == 0: return 0.0
    return gc / total
```

### Files modified
- `alienist/parse.py`: Add `--query` argument, load FASTA, compute GC at insertion detection, add columns to output
- `alienist/global_functions.py`: Add `gc_content()` function

## Verification

1. **TSV metadata:** Create a TSV from the existing SwissProt data for the example dataset. Run Alienist with `--metadata_format tsv` against `example_data/query.fasta`. Output should match the baseline from UniProt `.dat` format.
2. **max-target-seqs:** Run with default (25) and with `--max_target_seqs 0` (exhaustive). Both should detect the AMPC and Cry insertions. Default should produce smaller DIAMOND output.
3. **GC content:** Run with `--query example_data/query.fasta`. Check `.ins.tsv` for `insertion_gc`, `host_gc`, `gc_deviation` columns. The AMPC insertion (E. coli gene in Francisella) should show a positive GC deviation since E. coli (~50% GC) is GC-richer than Francisella (~32% GC).
