<p align="center">
  <img src="docs/images/alienist_logo.png" alt="Alienist: detecting foreign genetic elements" width="700">
</p>

# Alienist

Alienist determines the organism(s) present in a DNA sequence assembly and detects
foreign DNA — insertions, contamination, and genomic islands. It aligns query
sequences against UniProt protein databases with DIAMOND, assigns organisms per
contig, and reports a single ranked list of foreign regions
(`<basename>.foreign_regions.tsv`) that fuses gene insertions, organism conflicts,
compositional anomalies, and mobility genes, each with a confidence and a call.

## Installation

Alienist requires Python 3.12 or later; CI tests 3.12 and 3.13. DIAMOND is an
external dependency, installed through conda/mamba from bioconda. Alienist is not
on PyPI, so the Python package is installed from a clone of this repository.

```
mamba create -n alienist -c conda-forge -c bioconda python=3.13 diamond 'biopython>=1.88'
mamba activate alienist
git clone https://github.com/FOI-Bioinformatics/alienist
pip install ./alienist
```

Optional features have extra dependencies:

```
pip install "./alienist[report]"    # HTML/Plotly report
pip install "./alienist[classify]"  # nucleotide k-mer layer (sourmash)
```

## Download databases

`alienist download` fetches the reference databases the pipeline uses. Downloads
are resumable, so an interrupted transfer of a large file continues rather than
restarting.

```
# list the available datasets
alienist download --list

# fetch Swiss-Prot and build the ready-to-use databases (.dmnd + .sql)
alienist download swissprot -o ~/alienist_db --build
```

By default only the raw files are downloaded and the next command is printed. With
`--build` the ready-to-use database is also produced:

| Dataset | Contents | `--build` result |
| ------- | -------- | ---------------- |
| `swissprot` | UniProtKB/Swiss-Prot (reviewed) | DIAMOND `.dmnd` + SQLite `.sql` |
| `trembl` | UniProtKB/TrEMBL (unreviewed, very large) | DIAMOND `.dmnd` + SQLite `.sql` |
| `uniref90` / `uniref50` | UniRef clustered sequences | DIAMOND `.dmnd` + TSV metadata (taxdump auto-fetched) |
| `taxdump` | NCBI taxonomy dump | extracted `nodes.dmp` / `names.dmp` / `merged.dmp` |
| `gtdb` | GTDB R226 sourmash database | already usable by `classify` |
| `ncbi-viruses` | NCBI viruses sourmash database | already usable by `classify` |

The databases can also be built by hand; see [docs/usage.md](docs/usage.md).

## Quick start

Given a Swiss-Prot database (from `alienist download swissprot --build`) and a query
assembly:

```
# align the assembly against the protein database
alienist align --database swissprot.dmnd --query query.fasta --output query.blast

# assign organisms and detect foreign sequences
alienist parse --database swissprot.sql --input query.blast --output alienist_out \
    --basename query --query query.fasta
# -> ranked foreign calls in alienist_out/query.foreign_regions.tsv

# render an HTML report (requires the "report" extra)
alienist report --input alienist_out --basename query
```

The primary result is `<basename>.foreign_regions.tsv`: one ranked list of foreign
regions, so foreign DNA that does not interrupt a single gene — intergenic inserts,
multi-gene islands, prophage, contig-edge elements, and whole foreign contigs (a
plasmid or contaminant assembled separately, flagged when its dominant family differs
from the genome's) — is detected too, not only the per-gene insertions in
`<basename>.ins.tsv`. A compositional anomaly with no taxonomic or mobility
corroboration is reported as a low-confidence candidate rather than a confident
foreign call (a calibrated default, see below).

For large databases such as TrEMBL, the two-pass `screen` workflow is faster:

```
alienist screen --query query.fasta --database trembl.dmnd --metadata trembl.sql \
    --fast_database uniref90.dmnd --fast_metadata uniref90.tsv \
    --output alienist_out --basename query
```

## Command reference

| Command | Purpose |
| ------- | ------- |
| `download` | Fetch (and optionally build) reference databases |
| `build` | Build a DIAMOND database from a UniProt FASTA |
| `metadata` | Build SQLite metadata from a UniProt `.dat` file |
| `uniref_metadata` | Build TSV metadata from a UniRef FASTA (lineage from a taxdump) |
| `cluster` | Build a reduced representative DIAMOND database for the fast pass of `screen` |
| `align` | Run DIAMOND blastx alignment |
| `parse` | Assign organisms and detect foreign sequences |
| `screen` | Two-pass workflow: fast whole-assembly pass, then a sensitive re-alignment of insertion regions |
| `report` | Render a self-contained HTML report from a `parse` output directory |
| `classify` | Name foreign DNA with no protein hit, using a sourmash nucleotide database |
| `calibrate` | Tune the insertion- and region-call thresholds against a labelled benchmark |
| `evaluate` | Quantify performance against a labelled benchmark |

Run any command with `--help` for its options. The full workflow and the optional
layers are described in [docs/usage.md](docs/usage.md).

## Outputs

Per run, written to `<output>/<basename>.*`:

| File | Contents |
| ---- | -------- |
| `<basename>.query.tsv` | Per-contig organism assignments (incl. `lca`, `resolved_rank`, `assignment_confidence`) |
| `<basename>.foreign_regions.tsv` | Unified ranked list of foreign regions, fusing insertions, organism conflicts, compositional anomalies, protein-free (unassigned) regions and mobility genes into one `confidence`/`call` per region; also records a flanking target-site duplication (`tsd`) and, after `alienist classify`, the nucleotide-layer taxon and its host relation (`nucleotide_taxon`/`nucleotide_relation`), plus any smaller non-host match (`nucleotide_nonhost_taxon`/`nucleotide_nonhost_bp`) |
| `<basename>.ins.tsv` | Identified foreign insertions with a graded `foreign_call`, a `confidence`/`call`, a `mobility_evidence` tag, a flanking direct repeat length (`flank_direct_repeat`, the transposon/IS target-site duplication; it counts as region evidence from `tsd_min_length` bp, default 5) and a `codon_bias` (synonymous codon-usage distance vs the host; both need `--query`) |
| `<basename>.query_conflicts.tsv` | Contigs assigned to more than one family/genus |
| `<basename>.calls.tsv` | INS/DEL calls (short/large), sorted by start within each contig, with contigs in name order |
| `<basename>.calls_overview.tsv` | Call counts |
| `<basename>.summary.txt` | Human-readable run summary |
| `<basename>.run_info.json` | Provenance manifest: version, command, input SHA-256 checksums, DIAMOND version and command (from the align sidecar), full parameters, the effective scoring parameters, execution environment (Python/platform/git), and counts |
| `<basename>.composition.tsv` | Sliding-window compositional anomaly scan (on by default with `--query`; disable with `--no_composition_scan`) |
| `<basename>.region_taxonomy.tsv` | Per-region nucleotide classification (only with `alienist classify`) |
| `<basename>.report.html` | Interactive report (only with `alienist report`) |

## Optional analyses

- `--taxdump <dir>` (an NCBI taxdump directory with `nodes.dmp`/`names.dmp`, and `merged.dmp` to follow retired taxids)
  resolves family/genus by true taxonomic rank and grades each foreign call by how
  far the donor and host diverge (`divergence_rank`, `foreign_call` =
  foreign/suspect/native). Without it, family/genus fall back to the positional
  last-two lineage entries.
- The sliding-window GC/tetranucleotide anomaly scan (`<basename>.composition.tsv`)
  runs by default when `--query` is given, flagging compositionally atypical regions
  independent of protein hits. This catches non-coding foreign DNA the protein search
  misses -- genomic islands, prophage, intergenic inserts -- which on the benchmark are
  the only foreign regions found in several cases. Compositional-only anomalies stay
  low-confidence candidates unless corroborated. Disable with `--no_composition_scan`.
- The unified foreign-region caller is on by default (disable with
  `--no_foreign_regions`; `--region_merge_gap` coalesces adjacent features).
  `--min_donor_identity` admits a divergent foreign organism — matched only to a
  distant relative below `--expected_ident` — so it still wins its range and is
  reported. Low values also admit distant homologues of host proteins and add spurious
  regions; see [docs/usage.md](docs/usage.md) before lowering it. The call thresholds and the composition-only cap live in
  `alienist/_calibration.json` (calibrated against a genomic-island benchmark; see
  [docs/2026-07-12-region-calibration.md](docs/2026-07-12-region-calibration.md), most
  recently re-validated in
  [docs/2026-11-02-recalibration.md](docs/2026-11-02-recalibration.md)) and are
  re-tunable with `alienist calibrate --write_calibration`.

## Example data

The example dataset in `example_data/query.fasta` is a *Francisella* genome
(Novicida subspecies, strain FSC595) with two insertions:

1. An AMPC antibiotic-resistance gene (`AMPC_ECOLI`; *Escherichia coli* K12
   beta-lactamase), ~1 kbp, inserted into `SECA_FRATN` (*Francisella* protein
   translocase subunit SecA) at `NZ_JACVMB010000018.1 @ 16128`.
2. Two *Bacillus thuringiensis* genes, CryA and CryB, ~7.2 kbp, recombined at
   `NZ_JACVMB010000019.1 @ 46369-53631`.

After a run against Swiss-Prot:

- The AMPC insertion appears in `alienist_out/query.ins.tsv` (selected columns)
  ![The AMPC_ECOLI insertion in SECA_FRATN, in selected columns of query.ins.tsv](example_data/query.ins.png)
- The Cry recombination appears in `alienist_out/query.query.tsv` (selected columns)
  and `alienist_out/query.query_conflicts.tsv`
  ![Contig NZ_JACVMB010000019.1 assigned to Francisella and Bacillus, in selected columns of query.query.tsv](example_data/query.query.png)

Both tables are rendered from a real run's output with
`tests/eval/render_example_tables.py`, which needs Pillow.

## Testing

```
python -m pytest
```

The suite runs without DIAMOND for the unit, CLI, and parse-fixture tests. Gated
suites announce themselves when skipped (`pytest -ra`, on by default) and carry
markers, so they can be selected or excluded:

| Marker | Needs |
| --- | --- |
| `diamond` | the `diamond` binary on PATH |
| `sourmash` | the `sourmash` CLI (the `classify` extra) |
| `plotly` | plotly (the `report` extra) |
| `realdata` | `ALIENIST_REALDATA=1` and a Swiss-Prot database |
| `slow` | nothing; marks tests noticeably slower than the rest (`-m "not slow"` skips them) |

The opt-in real-data run validates the documented ground truth end to end:

```
ALIENIST_REALDATA=1 python -m pytest tests/test_realdata.py
```

It looks for `swissprot.dmnd` and `swissprot.sql` in `$ALIENIST_SWISSPROT_DIR`,
then in `~/alienist_bench/db` and `~/Desktop/UniProt`, and adds the rank-aware
checks when `$ALIENIST_TAXDUMP` names an NCBI taxdump directory. Both are what
`alienist download swissprot --build` and `alienist download taxdump --build`
produce. Besides `parse`, it runs `screen` and checks that the two-pass workflow
keeps contig ...019's host. See `tests/` for the details.

CI runs on pull requests: one job on Python 3.12 and 3.13 that lints with ruff,
runs the whole suite with DIAMOND and sourmash installed, and on 3.12 builds the
wheel and smoke-tests the installed package.

## Releasing

1. Open a `release/X.Y.Z` pull request that bumps the version in `pyproject.toml`
   and `alienist/__init__.py`, promotes the changelog's Unreleased section to
   `[X.Y.Z]`, and optionally adds curated notes as `docs/releases/vX.Y.Z.md`.
2. Merge it once CI is green.
3. Run the **Release** workflow from the Actions tab with the version (and, if
   `main` has moved on since, the release merge commit as `ref`). It checks that the
   commit is on `main`, that all three version sources agree and that the tag does
   not exist, then creates the annotated tag `vX.Y.Z` and publishes the GitHub
   release with the curated notes, or the changelog section when there are none.
