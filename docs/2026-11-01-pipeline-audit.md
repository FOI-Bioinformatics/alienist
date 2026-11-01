# Alienist pipeline audit (2026-11-01)

Scope: the pipeline as a whole on `main` at `de17148` (1.9.0 plus PR #81). Three
angles, run in parallel:

1. **End to end on real data.** Swiss-Prot (2026-09 release) fetched and built
   with `alienist download swissprot --build`, the NCBI taxdump with
   `download taxdump --build`, then `align`, `parse` (1 and 4 threads, with
   taxdump), the opt-in real-data suite, and `screen` on
   `example_data/query.fasta` (Francisella, 22 contigs), DIAMOND 2.2.8.
2. **Contracts between stages.** Every file one stage writes and another
   reads, checked by feeding a real writer's output to the real reader.
3. **Regressions from PR #81.** A fresh review of `49d1a84..de17148`, old
   versus new source on identical input.

Every finding below was reproduced (snippet or run, with the observed output)
unless marked *suspected*. Reproductions live in the session scratchpad and are
summarised here. Severity: **high** = wrong scientific result or silent loss of
a result; **medium** = crash or wrong auxiliary output on a realistic input;
**low** = edge case or cosmetic.

## 1. What works

| Stage | Result on real data |
|---|---|
| `download swissprot --build` | 7 min; 575,748 entries; ETag and Last-Modified recorded; no partial left; `entry_name` index built |
| `align` (exhaustive) | 2.6 min, 296,075 hits; provenance sidecar `matched` in `parse` |
| Real-data ground truth (`ALIENIST_REALDATA=1`, with taxdump) | 6 of 6 pass: Francisella host, AmpC in SecA on contig 018 graded foreign, Bacillus conflict on contig 019 |
| `parse --threads 1` vs `--threads 4` | every output byte-identical; 2 min 42 s vs 1 min 4 s |
| `screen` | 52 s; DIAMOND `--fast` actually passed; AmpC found |

## 2. High

**H1. The `screen` fast pass under-samples every tile and turns a host contig into a "foreign contaminant".**
`screen` asks DIAMOND for `--fast_max_target_seqs 25` per tile, and `--fast_tile
auto` makes 50 kb tiles, which hold about 50 genes. On contig 019 the Cry toxin
paralogs of Swiss-Prot take most of the 25 slots, the fast pass keeps 5,442 bp
of Francisella hits (27,440 bp exhaustive), Bacillus becomes the contig's
"host", and `add_foreign_contig_features` flags the whole 150 kb contig
(`42501-191429`, confidence 0.925, donor Bacillaceae) as foreign. The DIAMOND
mode is not the cause (`fast`, `default` and `sensitive` give the same result).
With the cap at 0 or 100 the host is Francisella again and only the true 15 kb
Bacillus region is called. The help text says the per-tile cap "approximates
per-region coverage"; at 25 per 50 kb it cannot. Location: `screen.py`
`--fast_max_target_seqs` default and `--fast_tile auto` (`align.py`).

**H2. Regression from PR #81: a donor whose family is unresolved is never foreign, however far its lineage diverges.**
`parse.families_differ` returns False whenever one side is the `no_fam`
placeholder. A UniRef cluster resolved only to the class Bacilli inserted into
an *E. coli* gene was `foreign_insertion=True` before the PR and is now
`False`/`native`, with `taxonomic_distance` 0.83, and it disappears from
`.foreign_regions.tsv`. The reasoning in the docstring ("may be the host's own
family") holds only when the donor's lineage is an ancestor of the host's; the
conflict-feature site (`parse.py:1191`) already checks the lineage, the
insertion sites (`parse.py:1255`, `1257`) and the foreign-contig site
(`parse.py:1967`) do not. Applies without `--taxdump`.

**H3. Regression from PR #81: the genome's dominant family can be the `no_fam` placeholder.**
`add_foreign_contig_features` picks `max(genome_family_numBP)`; in a UniRef50
run the clusters resolved above family pool under `no_fam` and can outweigh
the host family, after which `families_differ(x, 'no_fam')` is False for
every contig and whole-contig detection is silently off (`parse.py:1963`).
*Confirmed by mechanism on a constructed roll-up; not run on a UniRef50 database.*

**H4. The documented `screen` command with a UniRef fast database cannot work.**
README and `docs/usage.md` show `--database trembl.dmnd --metadata trembl.sql
--fast_database uniref90.dmnd`. Both passes are parsed with the one
`--metadata` (`screen.py:168`, `182`), and UniRef subjects are named
`UniRef90_*` while UniProt subjects are entry names. With UniProt metadata the
fast-pass parse finds no IDs and `screen` exits 1; with UniRef metadata it exits
0 but every sensitive-pass donor (`sp|...|ENTRY`) is "not found in the
database" and dropped, so 0 insertions are reported. There is no option for a
separate fast-pass metadata file.

**H5. A repeated `--sourmash_db` silently keeps only the last database.**
The dispatcher whitelists it as repeatable (`alienist.py:142`), but `classify`
and `screen` declare it `nargs='+'` with the default store action
(`classify.py:423`, `screen.py:249`). `--sourmash_db gtdb.zip --sourmash_db
viruses.zip` searches only the viral database; a nonexistent first database is
not even checked.

**H6. UniRef metadata built without a taxdump makes every species its own family.**
Without `--taxdump`, `uniref_metadata` writes lineage `[organism]`
(`uniref_metadata.py:179`) and `parse` takes `family = lineage[-2]`, which is
then the organism name. *E. coli* and *E. coli* K-12 MG1655 become two
families: an organism conflict, and the host's own strain called a donor at
confidence 1.0. Pre-existing; PR #81 fixed only the taxdump path. The tool only
warns that detection is "degraded".

## 3. Medium

- **M1. `classify` leaves the summary stale.** It re-scores `.foreign_regions.tsv`
  but not `.summary.txt` or the `run_info` counts; after a phage match lifts a
  region to medium, the summary says "0 of 1", `run_info` 0, and the report 1.
- **M2. Outputs from an earlier run are read as current.** Optional outputs
  (`.ins_regions.tsv`, `.composition.tsv`, `.foreign_regions.tsv`,
  `.region_taxonomy.tsv`) are never removed when a rerun into the same folder
  does not write them; `report` and `classify` then show the old foreign calls
  next to the new `.ins.tsv`.
- **M3. gzip is decided by file name on read but not on write.** `align -o
  aln.blast.gz` and `uniref_metadata -o meta.tsv.gz` write plain text, which
  `parse` then fails to decompress (`BadGzipFile`); a genuinely gzipped
  `.tsv.gz` metadata file is auto-detected as UniProt `.dat` and crashes.
- **M4. `classify` cannot read a gzipped query.** PR #81 (B3) made `screen` and
  `parse` accept one, but `classify.py:452` still uses plain `SeqIO.parse`;
  `screen --sourmash_db` with a `.fasta.gz` logs a warning, exits 0 and writes
  no `.region_taxonomy.tsv`.
- **M5. The duplicate-region fix in `classify` is incomplete.** PR #81 (B5)
  dedupes identical strings, but sourmash hashes canonical k-mers, so two
  copies of an element in opposite orientations still share an md5 and
  `multigather -U` aborts the run.
- **M6. `screen` cannot pass `--min_region_len` / `--merge_gap` to `classify`.**
  With `classify`'s default of 2,000 bp every insertion region shorter than
  that is reported `too_short_or_missing`.

## 4. Low

- **L1.** `report` plots an undefined (`''`) taxonomic distance as 0, which reads as an identical lineage.
- **L2.** `screen._drop_fast_pass_duplicates` measures overlap against the fast-pass HSP span including its insertion gap, so a same-subject hit inside the insert is dropped; with `--fast_database` the flank duplicates come back under other IDs and are not dropped.
- **L3.** If the first HEAD request fails, the `.part.json` record holds only the URL, and a later resume against a new release is accepted without validation or `If-Range`.
- **L4.** The DIAS mapping of `--composition_zthreshold` rounds down (2.5 admits |z| 2.1) and any value below 1 disables the gate.
- **L5.** *Suspected impact:* the leave-one-out host GC has no minimum flank length; with 2 x 40 bp of flank 7 % of native inserts get |GC deviation| >= 0.10 (0 % before), enough for a spurious "suspect" call.
- **L6.** Alignment provenance is reported "stale" for a gzipped copy of the same alignment (checksum of the compressed bytes).
- **L7.** A user calibration overlay (`ALIENIST_CALIBRATION` or `~/.config/alienist/calibration.json`) silently overrides what `calibrate --write_calibration` just wrote.
- **L8.** `download --build` cannot be rerun: `metadata` refuses an existing `.sql` after DIAMOND has been rebuilt. *Suspected:* an interrupted `metadata` build leaves a partial `.sql` that `parse` accepts.
- **L9.** A phage match is left blank instead of foreign when the host genus cannot be read, contrary to the documented rule.
- **L10.** `parse` writes one ROI per host HSP without removing duplicates, so `screen`'s sensitive pass aligns a region twice and appends both copies.
- **L11.** `download uniref90 --build` builds only the TSV metadata, not the `.dmnd` that `CLAUDE.md` says it produces.
- **L12.** `evaluate` now stops the whole benchmark on one truth file without a contig on a multi-contig case (PR #81, A8) instead of skipping that case.

## 5. Suggested order

1. H2 and H3 (regressions from PR #81): decide a family mismatch from lineage divergence when a family is unresolved, and never take the placeholder as the genome family.
2. H1: raise the fast-pass target cap (or scale it with tile size) and add a real-data `screen` assertion that contig 019 keeps Francisella as host.
3. H4: a `--fast_metadata` option for `screen` (or document that the fast database must share the metadata's ID namespace), and fix the README example.
4. H5 (`action='extend'`) and H6 (require a taxdump for UniRef metadata, or leave family/genus unresolved without one).
5. The medium items, then the low ones.

## 6. Remediation record (2026-11-01, branch `fix/pipeline-audit-2026-11-01`)

Every finding above is fixed, in the order of section 5, each with a test that
fails without its fix (or, for the end-to-end findings, a real-data check).
Suite after the last commit: 583 passed, 8 skipped (the opt-in real-data cases);
with `ALIENIST_REALDATA=1` against the Swiss-Prot built here, 8 of 8 pass,
including two new `screen` checks. `ruff` clean. Goldens: only the `run_info`
parameter lists gained the two new parameters (`extra_metadata`,
`gc_min_host_length`); no call, score or coordinate moved.

| Findings | Change |
|---|---|
| H2, H3 | `families_differ` decides from the lineages when a family is unresolved (different when they diverge, not when one is an ancestor); the genome family is the largest resolved one |
| H1 | `screen --fast_max_target_seqs` defaults to 4 targets per kb of tile (200 per 50 kb auto tile; the longest contig when untiled). Fast-pass time unchanged; contig 019 keeps Francisella. DIAMOND `--range-culling` would be the per-region cap but requires frameshift mode |
| H4, L11 | `screen --fast_metadata` and `parse --extra_metadata`; `download uniref*/--build` also builds the `.dmnd`; README and usage examples fixed |
| H5, H6 | `--sourmash_db` accumulates across repeats; UniRef metadata without a taxdump writes an empty lineage and blank family/genus |
| M1-M6 | classify refreshes summary/run_info, reads gzipped queries, dedupes reverse-complement copies; parse removes stale optional outputs; `.gz` outputs are gzip and gzipped TSV metadata is detected; screen forwards `--min_region_len`/`--merge_gap` |
| L1-L10, L12 | as listed in the changelog's "low" section |

`gc_min_host_length` (400 bp) is a new calibratable parameter, chosen by
measurement: a native 2 kb insert reads |GC deviation| >= 0.10 against 80 bp of
host 7.8 % of the time, 200 bp 0.76 %, 400 bp 0.03 %.

Still open (decisions, not defects): the design observations of the 2026-10-28
audit (section 2) and the re-derivation of `_calibration.json` it calls for.
