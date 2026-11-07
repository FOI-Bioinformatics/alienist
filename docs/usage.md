# Alienist usage guide

This guide covers the full workflow and the optional layers. For a quick start see
the [README](../README.md).

## 1. Obtaining databases

### With `alienist download`

`alienist download <dataset>` fetches a dataset from its canonical mirror and, with
`--build`, produces the ready-to-use database. Downloads resume after an
interruption: when `curl` or `wget` is on PATH they are used, otherwise a
pure-Python HTTP Range fallback continues from the partial file. Files are written
to a `.part` sidecar and renamed only once complete.

```
alienist download --list
alienist download swissprot -o ~/alienist_db --build
alienist download taxdump  -o ~/alienist_db --build
alienist download gtdb     -o ~/alienist_db          # sourmash DB, no build needed
```

`--build` behaviour per dataset:

- `swissprot` / `trembl`: build the DIAMOND database (`<name>.dmnd`) and, from the
  `.dat` file, the SQLite metadata (`<name>.sql`).
- `uniref90` / `uniref50`: build the DIAMOND database (`<name>.dmnd`) and the TSV
  metadata (`<name>.tsv`). UniRef lineage is resolved from an NCBI taxdump; supply one with `--taxdump <dir>` or let it be fetched
  automatically. The lineage follows the UniProt OC convention (it ends at the
  genus) and the TSV carries `family` and `genus` columns resolved by true rank,
  which `parse` prefers over its positional guess. A cluster whose common taxon
  sits above the family (common in UniRef50) gets an unresolved family, which is
  compared through the lineages: it differs from the host when the lineages diverge,
  and not when one is an ancestor of the other or no lineage is known.
- `taxdump`: extract `nodes.dmp`, `names.dmp` and `merged.dmp` into `<output>/taxdump`.
  `merged.dmp` maps retired taxids to their replacements. It is optional when you
  supply your own directory, but without it a retired taxid stays unresolved.
- `gtdb` / `ncbi-viruses`: these are already sourmash databases; nothing is built.

An already-present file is skipped (after a size check against its own
`.provenance.json`); `--force` re-fetches it. A partial download (`<file>.part`)
is resumed only when the upstream file is still the one it was started from
(ETag / Last-Modified / size, recorded in `<file>.part.json` and checked with a
HEAD request before resuming); a partial left from an earlier UniProt release, or
one with no record, is discarded and fetched afresh.

### By hand

```
# Swiss-Prot sequences and metadata
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz

alienist build    --input uniprot_sprot.fasta.gz --output swissprot.dmnd
alienist metadata --input uniprot_sprot.dat.gz   --output swissprot.sql
```

The metadata database is optional. Building the `.sql` once is worthwhile when the
tool is used more than once, since parsing the `.dat.gz` on every run is slower.

`build` reads a gzipped input through to its end-of-stream marker before starting
DIAMOND and stops if the archive is truncated, because `diamond makedb` otherwise
stops silently at the cut and produces a partial database. `metadata` and `parse`
also report a truncated `.dat.gz` as an error.

## 2. Alignment

```
alienist align --database swissprot.dmnd --query query.fasta --output query.blast
```

`align` checks the query before starting DIAMOND. It stops on an empty file, a file
with no FASTA header, and records that have a header but no sequence (which DIAMOND
rejects without naming them), and warns when the input looks like protein: `align`
runs blastx, which needs a nucleotide query.

By default `align` runs an exhaustive search (`--max_target_seqs 0`). This is
correct but slow for whole genomes, because DIAMOND applies the hit cap per query
sequence (per contig, not per gene). For a faster whole-genome run use `--tile`,
which splits each contig into overlapping windows so the cap applies per region,
then remaps hits back to genome coordinates:

```
alienist align --database swissprot.dmnd --query genome.fasta --output genome.blast --tile 50000
```

Pass `--tile auto` to let Alienist pick the tile size from the genome: it tiles
(50000/5000) only when a contig is longer than one tile, and otherwise aligns whole.
The `--tile_overlap` is the largest feature the tiling keeps intact (a gene or
insertion up to that length is always inside one tile), so set it above the largest
expected gene plus insertion.

With very small tile blocks DIAMOND can deadlock when using all CPU cores; if
`align --tile` stalls, pass a lower `--threads` (for example `--threads 4`).

The remaining `align` options are passed to DIAMOND: `--sensitivity` (default
`sensitive`; lower modes are much faster against large databases), `--evalue`
(default 1e-5), `--min_identity` and `--query_cover` (percent filters that prune
weak hits and shrink the output; off by default), and the resource settings
`--block_size`, `--index_chunks` and `--tmpdir` for large databases such as full
TrEMBL. `--db` is an alias of `--database`.

## 3. Parsing

```
alienist parse --database swissprot.sql --input query.blast --output alienist_out \
    --basename query --query query.fasta
```

`parse` assigns an organism to each contig, detects insertions and deletions from
the alignment gaps, identifies inserted sequences that map to a protein, and scores
each identified insertion. Supplying `--query` enables the compositional signals
(GC deviation and tetranucleotide-usage deviation) used in the confidence score.
`--query` should be the assembly the alignment was made from: `parse` warns, with
examples, when contigs in the alignment are missing from it, since those contigs get
no GC or composition signals, and stops when the file cannot be read as FASTA.

Candidates are ranked per contig by number of proteins, then mean identity, then
total mapped bp. A candidate that ties exactly on all three is resolved to the lowest
taxid, so results do not depend on DIAMOND's output order. Closely related strains
often tie this way, so the `name` and `taxid` in `<basename>.query.tsv` may be one
representative of several: read them together with `lca` and `num_tied_candidates`,
which cover the candidates within `--lca_margin` of the winner's median identity.

`--threads N` parallelises the per-contig assignment (fork on Linux, spawn on
macOS; the output is identical either way). The gain is modest and saturates
early, about 1.5x reached at `--threads 2` on a 22-contig benchmark, because one
long contig bounds the run; values above a handful add serialisation cost
without further gain. `--db` and `--swissprot` are aliases of `--database`.
`--identity_key` selects the identity strategy and has a single valid value;
`--composition_scan` is a deprecated no-op kept for older command lines (the
scan now runs by default with `--query`; `--no_composition_scan` disables it).

### Unified foreign-region calls

`parse` also writes `<basename>.foreign_regions.tsv`, one ranked list of foreign
regions that fuses every signal — intra-gene insertions, organism-conflict
subranges, compositional anomalies, protein-free (`unassigned`) regions and mobility
genes — into a single `confidence`/`call` per region. This detects foreign DNA that
does not interrupt a single gene (intergenic non-coding inserts, multi-gene islands,
prophage, contig-edge elements), which the per-insertion output alone misses. The
taxonomy component is damped by the host contig's assignment confidence, so a
family mismatch on a reference-bias (nearest-relative) host is not over-called. Disable
with `--no_foreign_regions`; adjust region coalescing with `--region_merge_gap`.

`--min_donor_identity` lowers the identity threshold for secondary (non-host)
organisms during the per-contig assignment, so a foreign block from a species absent
in the reference database — matched only to a distant relative below `--expected_ident`
— still wins its range and is reported as a foreign region.

Lower it with care. A distant homologue of a host protein can pass the same threshold,
so low values add regions that are not foreign. On the example assembly against
Swiss-Prot:

| `--min_donor_identity` | Regions | High | Medium | Largest organism by assigned bp |
| --- | --- | --- | --- | --- |
| 90 (default) | 71 | 3 | 1 | *F. tularensis* SCHU S4, 181 kb |
| 70 | 297 | 38 | 99 | *F. tularensis* SCHU S4, 181 kb |
| 50 | 891 | 13 | 234 | *E. coli* K12, 597 kb |

The 38 high regions at 70 include 30 from one family (Merismopediaceae), and at 50
two *Francisella* contigs are called `foreign_contig` and the region holding the
*E. coli* AmpC insert names *Drosophila* as its donor. These figures come from a single
assembly, so treat regions found only at a lowered value as candidates to verify, and
compare with a run at the default. `parse` warns, on the terminal and in
`<basename>.summary.txt`, when the largest organism got most of its bases through
this threshold rather than through `--expected_ident`. That check does not cover the
pattern at 70, where the host stays largest.

Metadata format is detected from the file extension; use `--metadata_format` to
override. For custom (non-UniProt) databases whose sequence headers contain `|`
characters, add `--do_not_split_id`.
`--extra_metadata <file>` (repeatable, any format) supplies entries for subjects
the main metadata does not describe, for an alignment against two databases that
name proteins differently; `screen --fast_metadata` uses it. An ID present in
both takes the main metadata's entry.

### Rank-aware foreign calls

```
alienist parse ... --taxdump ~/alienist_db/taxdump --foreign_rank_threshold family
```

With a taxdump, family and genus are resolved by their true taxonomic rank, and
each foreign insertion is graded by how far the donor and host diverge
(`divergence_rank`). An insertion is called `foreign` at or above
`--foreign_rank_threshold`; a within-threshold but compositionally atypical or
mobility-associated insertion is called `suspect`; otherwise `native`.

### Compositional anomaly scan

```
alienist parse ... --query query.fasta
```

The scan runs by default (opt out with `--no_composition_scan`). It slides a window along each contig and flags regions whose GC or
tetranucleotide composition deviates from the contig background, independent of any
protein hit. Windows are robustly z-scored (median/MAD, leave-one-out) and flagged
by a genome-wide Benjamini-Hochberg q-value (`--composition_fdr`, default 0.05).
Because the windows overlap, the false-discovery rate is approximate. Contigs too
short to estimate a background are reported as `untestable` rather than dropped.
SigHunt/Alien_hunter-inspired options (`--composition_background local`,
`--composition_informative`, `--composition_score dias`) are available.

## 4. Two-pass screening for large databases

Aligning a whole assembly at high sensitivity against a large database (such as
full TrEMBL) is slow. `screen` runs a fast pass over the whole assembly, then a
sensitive re-alignment restricted to the regions that look like unidentified
insertions.

```
alienist screen --query query.fasta \
    --database trembl.dmnd --metadata trembl.sql \
    --fast_database uniref90.dmnd --fast_metadata uniref90.tsv \
    --output alienist_out --basename query
```

The fast pass uses a reduced database when `--fast_database` is supplied. A reduced
database can be a UniRef database (`alienist download uniref90 --build` builds both
`uniref90.dmnd` and the `uniref90.tsv` metadata) or one built from TrEMBL by
clustering (below). A UniRef database names its proteins `UniRef90_*`, not by
UniProt entry name, so pass its metadata as `--fast_metadata`: the fast pass is
parsed with it, and the final parse reads both files, because the merged
alignment holds fast-pass rows in one naming and sensitive-pass rows in the
other. Without it the fast-pass parse finds none of its subjects in the main
metadata. A database built with `cluster` keeps the UniProt names and needs no
`--fast_metadata`:

```
alienist cluster --input uniprot_trembl.fasta.gz --output trembl_rep.dmnd --approx_id 50
```

A reduced database holds a cluster representative rather than the closest protein,
so with `--fast_database` the sensitive pass also re-aligns each insertion the fast
pass identified, together with the host gene it interrupts. The donor is then named
from the full database: on the example assembly, `AMPC_ECOLI` rather than the
representative `AMPC_YEREN`. Foreign regions that are not insertions are not
re-aligned, so a foreign gene that the reduced database holds only as a divergent
representative can stay a low-confidence compositional candidate.

`cluster` builds the full DIAMOND database from `--input` unless `--db` points at
an existing one. `--method linclust` is linear-time and faster for very large
inputs, `--memory_limit` is passed to DIAMOND (for example `16G`), and
`--keep_intermediate` keeps the cluster table and representative FASTA.

`screen` runs `align` and `parse` internally and forwards an explicit subset of
their options to the final analysis: `--taxdump`, `--foreign_rank_threshold`,
`--expected_ident`, `--min_donor_identity`, `--lca_margin`, `--min_ins_del_size`,
`--region_merge_gap`, `--composition_window`, `--composition_step`,
`--composition_fdr`, `--composition_background`, `--composition_local_span`,
`--composition_score`, `--composition_zthreshold`, `--composition_informative`,
`--no_foreign_regions`, `--no_composition_scan`, and (for the nucleotide layer)
`--scaled`/`--ksize`.
Anything not given keeps `parse`'s own default. The fast-pass parse, whose only
job is to emit the insertion regions for the sensitive pass, also
receives the options that decide which regions it emits: `--expected_ident`,
`--min_donor_identity` and `--min_ins_del_size`.

`--threads` sets DIAMOND's thread count for both alignment passes; the parse
steps take their worker count from the separate `--parse_threads`, because parse
starts its workers after loading the metadata database and a DIAMOND-sized value
there can exhaust memory on a large database (see the `--threads` note under
Parsing for what to expect from it).

The two passes are tuned separately: `--fast_sensitivity` (default `fast`) and
`--fast_max_target_seqs` for the whole-assembly pass, `--sensitive_sensitivity`
(default `very-sensitive`) and `--sensitive_max_target_seqs` for the re-alignment
of insertion regions, and `--region_padding` adds flanking bp around each region
before that re-alignment. `--keep_intermediate` keeps the work directory
(`<basename>_screen_work`) that is otherwise removed on success and on failure.
`--db` is an alias of `--database`.

These options are declared once in `alienist/cli_args.py` and shared by both
commands, so a new `parse` option is reachable through `screen` by construction;
a test asserts this list matches the code.

The fast pass tiles the assembly by default (`--fast_tile auto`): DIAMOND's hit
cap is per query sequence, so without tiling a closed genome (a single contig)
would be capped to `--fast_max_target_seqs` hits in total. The cap therefore
scales with the tile by default: 4 target proteins per kb (200 per 50 kb tile;
with tiling off, 4 per kb of the longest contig), which keeps several targets
per gene. A flat cap of 25 per tile kept fewer targets than a tile has genes, and
on the example assembly let the many Swiss-Prot Cry toxins crowd Francisella out
of contig 019. Pass an explicit value (0 = no cap) to override.

## 5. Nucleotide layer for foreign DNA with no protein hit

The protein path cannot name insertions that are not a recognisable protein
(non-coding islands, IS elements, prophage). `classify` names those flagged regions
with sourmash (k-mer MinHash) against a nucleotide reference database.

```
alienist classify --input alienist_out --basename query --query query.fasta \
    --sourmash_db ~/alienist_db/gtdb-reps-rs226-k31.dna.zip \
                  ~/alienist_db/ncbi-viruses-2025.01.dna.k=31.sig.zip \
    --scaled 50
```

`classify` reads the regions of interest emitted by `parse` (unidentified large
insertions from `--emit_ins_regions`, and anomalous windows from the
composition scan), merges adjacent ones, and reports the best-matching organism
per region in `<basename>.region_taxonomy.tsv`. Searching a bacterial and a viral
database together is recommended, since genomic islands are frequently prophage.
Keep the query `--scaled` at or below the smallest database's scaled value (use
`--scaled 50` when the NCBI-viruses database is included). Each database is searched
separately and the match holding the largest fraction of the region's hashes becomes
the best match, so bases shared by matches from different databases are counted for
each of them. References with a viral name and a sketch above 1 Mb are ignored and
named in the log. No phage of that size is known, and NCBI-viruses 2025.01 holds 92
such entries: giant viruses, but also what look like bacterial assemblies. *Salmonella
phage S.Kent 1-2-1* sketches to about 3.2 Mb and matched random *Salmonella* LT2 windows.
The limit does not catch every such entry: *Escherichia phage ECO111 5-P* (612 kb), from
the same submission series, shares 3.5-4.6 kb with six flagged *Salmonella* regions. Check
a viral `nonhost_taxon` against the reference's size and source before relying on it.
With the limit, 4 of 40 random 5 kb *Salmonella* windows had a non-host match, of 50-250
bp, and 0 of 40 on the example assembly; without it, 40 of 40 in a simulation on the
same *Salmonella* windows. Regions within
`--merge_gap` bp (default 5000) are merged first, and merged regions shorter than
`--min_region_len` bp (default 2000) are skipped as too hash-poor to classify. The
`screen` workflow can run this step automatically with `--sourmash_db`, and
forwards `--min_region_len`, `--merge_gap`, `--scaled` and `--ksize` to it; the
default minimum skips most single-gene insertions, so lower it there to classify
them.

`classify` searches in two stages on a single thread. `sourmash prefetch` scans each
database once for genomes sharing a hash with any region, and `sourmash multigather`
then searches only those genomes for each region. Searching the whole database once
per region gives the same best matches at much greater cost. On an Apple M3 Pro laptop,
against GTDB R226 representatives (3.6 GB) alone or with NCBI-viruses 2025.01 at
`--scaled 50`:

| Run | Regions | CPU time, 1.11.0 | CPU time, two stages | Peak memory, two stages |
|---|---|---|---|---|
| Example assembly, GTDB | 19 | 72 min | 2.7 min | 3.8-4.0 GB |
| *Salmonella* LT2 benchmark case, GTDB | 49 | 152 min | 9.3 min | 2.9 GB |
| Example assembly, both databases | 19 | stops with an error | 4.1 min | 2.9 GB |
| *Salmonella* LT2 benchmark case, both databases | 49 | 203 min | 11 min | 2.5 GB |

The two-stage runs ran one at a time. The 1.11.0 runs shared the machine with other work,
which inflates CPU time: one region alone took 2.7 min, which gives about 50 and 130 min
for GTDB. Peak memory varied between runs of the same search, so plan for about 4 GB;
1.11.0 reached 3.3 GB on one region alone, and a reduction was not established.

With GTDB alone, `.region_taxonomy.tsv` and `.foreign_regions.tsv` were byte-identical
to 1.11.0 on both genomes. With both databases on *Salmonella*, only `nonhost_taxon` and
`nonhost_bp` differed. These are two genomes on one machine, so treat the figures as an
indication; the gain depends on how many genomes share a hash with the regions. The
number of merged regions is logged at the start of a run. To reduce it, raise
`--merge_gap` or `--min_region_len`.

Each classified region gets a `host_relation`. The best match's genus is the first
capitalised word of its name that is not an accession, a rank or qualifier word
(`subsp.`, `strain`, `serovar`, ...), a viral word or a family or order name (ending in
-viridae, -virinae, -virales or -aceae), so *uncultured human fecal virus* has none; a different genus from the dominant
organism's is `foreign`, the same genus is `host`, and a name with no recognisable
genus is left blank. A phage or virus match is `foreign` even when its name carries
the host genus, since phage are named after their host (*Escherichia phage Lambda*).
A viral best match also has to cover at least 5% of the reference (`f_match`,
`MIN_VIRAL_F_MATCH`), whatever genus its name carries, and is `weak` otherwise.
NCBI-viruses 2025.01 holds virus-named entries below the 1 Mb limit that look like
bacterial assemblies or carry bacterial DNA, such as *Escherichia phage ECO111 5-P*
(612 kb) and *Campylobacter phage A18a* (about 170 kb). They share a few kb with
ordinary chromosome of other genera, under 2% of the reference.

The value was set on a prophage benchmark: 28 complete RefSeq genomes of 22 genera
(`tests/eval/prophage/`), prophages called with PhiSpy 5.0.10, regions classified
against NCBI-viruses alone so that every best match is viral. Regions sharing at
least 3000 bp with their best match, which would otherwise be `foreign`:

| Regions | Over a PhiSpy prophage: kept at 5% / 10% | Elsewhere: kept at 5% / 10% |
| --- | --- | --- |
| Flagged by the composition scan | 20 of 20 / 15 of 20 | 8 of 43 / 4 of 43 |
| 10 kb tiles across each prophage | 129 of 133 / 88 of 133 | |
| Whole prophages | 49 of 49 / 44 of 49 | |
| Random 5 and 20 kb windows, 10 kb or more from a prophage | | 18 of 33 / 11 of 33 |

The random windows are 1680 in all; 33 had a viral best match sharing 3000 bp or more.
A flagged region often holds only part of a prophage, which is why 10% lost real
prophage matches. The regions marked "elsewhere" are not all false: several lie in
phage DNA PhiSpy did not call, such as *Lactococcus lactis* IL1403 bIL311, satellite
phages in *Streptococcus*, further prophages in *E. coli* O157 Sakai, phage-plasmids in
*Klebsiella pneumoniae*, and the *Pseudomonas aeruginosa* PAO1 pyocin region. Others
match a virus-named reference across the whole window outside any known prophage
(*Pseudomonas phage* Y5 to Y13 on PAO1), which no threshold on `f_match` can separate;
the cause was not established.
A cap on the size the reference appears to have (`match_bp / f_match`) added little
over 5% and would remove large phages. The benchmark has 20 flagged prophage regions in
8 genomes, so the value is an estimate. Two regions with the same
sequence, in either orientation, are sketched once and share the result.

The relation describes only the best match, and a window that is mostly host DNA
has the host as its best match even when it holds a foreign insert. `nonhost_taxon`
therefore names the largest later match that is foreign to the host, and `nonhost_bp`
estimates the bases of all such matches from one database, the one with the largest
total. Both are empty when the best match
is itself foreign. They do not change the relation or the score, and they need
checking before use, because they often rest on very little. With GTDB
representatives (scaled=1000), 1000 bp is a single hash. Against GTDB R226, on the
example assembly and random 20 kb windows:

| Windows | Tested | With a non-host match |
| --- | --- | --- |
| Region holding the *E. coli* AmpC insert | 1 | 1 (*Leclercia*, 1000 bp) |
| Region holding the *Bacillus* Cry insert | 1 | 0 |
| Other flagged regions (no known insert) | 17 | 2 (*Geothrix*, 1000 bp each) |
| Random *Francisella* | 5 | 0 |
| Random *Salmonella* | 8 | 0 |

The two *Geothrix* matches come from contig ends that share most of their sequence,
so they are one signal rather than two, and they are as large as the AmpC match. A
single-hash match therefore does not by itself show foreign DNA, and its absence does
not show the region is free of it. These figures come from a small set of windows.

A foreign best match sharing less than `--min_foreign_bp` bp with the region (default
3000; `match_bp` estimates the shared bases) gets the relation `weak` instead of
`foreign`, and no score bonus. This matters mostly when the database lacks the host
genus, since a native region's best match is then whatever shares a few k-mers with
it. Regions below, with the host genus removed from GTDB R226 representatives (the
four genomes are the *Francisella*, *Salmonella* and two *E. coli* benchmark cases;
planted blocks are real DNA of another genus inside 15 kb of native sequence):

| Regions | Tested | Foreign, no minimum | Foreign, 3000 bp |
| --- | --- | --- | --- |
| Random 5 kb windows | 80 | 42 | 3 |
| Random 20 kb windows | 40 | 30 | 12 |
| Planted 2 kb block | 20 | 19 | 6 |
| Planted 5 kb block | 20 | 20 | 18 |
| Planted 10 kb block | 20 | 20 | 19 |

The minimum removes matches resting on little sequence, but not every false foreign
call. Of the 12 remaining 20 kb windows, 5 match related Enterobacteriaceae such as
*Citrobacter*, and 7 match unrelated taxa with 3-5 kb shared; the cause of those was not
established. In the *Francisella* case, which has no close relative in the database, 10
flagged and random windows read as foreign without the minimum and none with it. The minimum also costs sensitivity to small inserts, as the 2 kb row
shows. With the host genus present, no flagged or random *Francisella* or *Salmonella*
window is affected, and 8 of the 29 flagged *E. coli* windows with a foreign best match
become `weak`.

In full `classify` runs with the host genus removed, the example assembly went from 4
`high` and 5 `medium` regions to 3 and 1, the same calls as with the host present. The
*Salmonella* LT2 case went from 7 and 25 to 1 and 16, which is still many, because of
related genera. Of its 32 called regions, 2 overlapped a known island; both fell to
`low`, so the minimum can also remove a call on real foreign DNA when its only support
is a small match. These figures describe one database and a few genomes, and are not a
calibration.

Because the minimum does not remove all of these, `classify` warns when no region matched
the host genus. Check then whether the database contains it.

`--sourmash_db` may be given once with several paths or repeated; every database is
searched. `classify` writes the taxon, the relation and the non-host match back into
`<basename>.foreign_regions.tsv` (`nucleotide_nonhost_taxon`, `nucleotide_nonhost_bp`),
re-scores the regions it touched, and refreshes
the foreign-region section of `<basename>.summary.txt` and the counts in
`<basename>.run_info.json` to match. A later `parse` into the same folder removes
the now-stale `.region_taxonomy.tsv`.

## 6. Reporting

```
alienist report --input alienist_out --basename query
```

`report` renders a self-contained HTML file (`<basename>.report.html`). It opens with
the ranked foreign regions, followed by the evidence behind them: the organism
composition, a foreign-insertion confidence view, an insertion location map, the
compositional anomaly track, tables of insertions and organism conflicts, and, after
`classify`, the foreign DNA named by the nucleotide layer. It closes with notes on
methods and interpretation.
Plotly.js is embedded by default; `--cdn` loads it from a CDN for a smaller file
that needs network access to view. Requires the `report` extra.

## 7. Calibration and evaluation

The insertion and foreign-region confidence scores are heuristic evidence indices,
not probabilities. The cut-offs that turn them into calls, and the weights of the
region score, can be tuned against a labelled benchmark.

```
alienist calibrate --benchmark_dir benchmark --write_calibration
alienist evaluate  --benchmark_dir benchmark
```

`calibrate` reports precision/recall with an ROC/PR sweep for each kind of case it
finds and, with `--write_calibration`, writes the chosen parameters to
`alienist/_calibration.json`, which `parse` loads at import. Insertion thresholds
are written only with at least 12 labelled insertions, including two or more of each
class, and region parameters only when the region data suffice; otherwise the
existing values stay. The shipped file holds region parameters only: the benchmark
labels a single true foreign insertion, so the insertion thresholds remain at their
defaults (see `docs/2026-11-02-recalibration.md`). `evaluate` reports the metrics `calibrate` does not:
false-negative-aware detection precision/recall/F1, organism-assignment accuracy,
and composition-scan recall against genomic-island truth. A benchmark case is a
directory holding a `<basename>.ins.tsv` and/or `<basename>.foreign_regions.tsv` (and
optionally `.query.tsv` / `.composition.tsv`) plus a `truth.json`; `--truth_name`
changes that file name. `tests/eval/build_region_benchmark.py` assembles the region
benchmark.
Both commands write a machine-readable copy of their report with
`--json_output`, and `calibrate --calibration_out` writes the calibration to a
path of your choice instead of the package file.

The high cut-off is the middle of the range of thresholds that reach the best F1.
The medium cut-off is the highest threshold that still reaches the recall target
(95 %), or, when the high cut-off already reaches it, the midpoint between the
highest-scoring negative and the high cut-off. The area under the
precision-recall curve is reported as the step-wise average precision, and a ROC
AUC is "undefined" when the labelled set has only one class. A user calibration
overlay (`$ALIENIST_CALIBRATION` or `~/.config/alienist/calibration.json`) is
loaded after the packaged file and wins; `calibrate` warns when it overrides a
value just written. `evaluate` reports a case whose truth it cannot read (for
example a truth file with no contig on a multi-contig case) and carries on with the
others, exiting non-zero. Re-run `calibrate` after upgrading across a release that
changes the scoring signals; 1.10.0 is one.
