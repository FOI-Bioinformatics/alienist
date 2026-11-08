# Changelog

All notable changes to Alienist are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.13.0] - 2026-11-08

### Changed
- `classify`: a viral best match is `weak`, with no score bonus, unless the region covers
  at least 5% of the reference (`f_match`, `MIN_VIRAL_F_MATCH`), whatever genus its name
  carries. Virus-named entries in NCBI-viruses 2025.01 below the 1 Mb limit that look
  like bacterial assemblies or carry bacterial DNA (*Escherichia phage ECO111 5-P*, 612
  kb; *Campylobacter phage A18a*) could otherwise give a foreign call on a few kb shared.
  The value comes from a prophage benchmark of 28 genomes (`tests/eval/prophage/`,
  `docs/usage.md`): on flagged regions it kept 20 of 20 prophage matches and 8 of 43
  others; 10% kept 15 of 20.
- Biopython 1.88 or later is required. Biopython 1.86 warned about text before the first
  FASTA header and skipped it, so a plain-text `--query` read as an assembly with no
  sequences; 1.88 rejects it, and `parse` reports the file as unreadable. 1.88 also
  rejects blank lines before the first header.

### Fixed
- `classify` takes a genus only from a capitalised word that is not a family or order
  name. *uncultured human fecal virus* in NCBI-viruses 2025.01 read as genus "human", so
  its matches were foreign by the genus rule on any host, and *Myoviridae environmental
  samples* read as genus "myoviridae". Such names now have no genus.
- `classify` no longer stops with "detected overwritten outputs" from `sourmash
  multigather` when two regions of different sequence have the same sketch, as with
  near-identical prophage copies that differ only outside the sampled k-mers (seen in
  *Clostridioides difficile* 630). Both regions now get the match; before, one would have
  been reported without a match had the search not stopped.

## [1.12.0] - 2026-11-06

### Changed
- `classify` searches in two stages: `sourmash prefetch` reduces each database to the
  genomes sharing a hash with any region, and `multigather` searches only those.
  Against GTDB R226 representatives, CPU time fell from about 50 to 2.7 minutes on the
  example assembly (19 regions) and from about 130 to 9.3 minutes on *Salmonella* LT2 (49
  regions), with byte-identical outputs on both. Peak memory is about 4 GB, and a reduction
  was not established; see `docs/usage.md`.
- A `classify` failure against one of several databases now names that database.
- `classify` searches each database with its own `multigather` and merges the matches by
  the fraction of the region they hold. `nonhost_bp` sums the matches of one database,
  the one with the largest total, because matches from different databases can claim the
  same bases.

### Fixed
- `classify` no longer stops with an `AssertionError` from `sourmash multigather` when
  databases of different scaled values are searched together, as with the recommended
  GTDB and NCBI-viruses pair. It occurred on the example assembly, in 1.11.0 as well, and
  the matches in the finer database below a first coarse match were otherwise lost.
- `classify` ignores references with a viral name and a sketch above 1 Mb, and logs them.
  NCBI-viruses 2025.01 holds what look like bacterial assemblies named as phage, which
  otherwise matched most random windows of a *Salmonella* genome.

## [1.11.0] - 2026-11-05

### Added
- `classify` reports a non-host match below the best match: `nonhost_taxon`/`nonhost_bp`
  in `.region_taxonomy.tsv`, `nucleotide_nonhost_taxon`/`nucleotide_nonhost_bp` in
  `.foreign_regions.tsv` and a note in the report. A window that is mostly host DNA has
  the host as its best match, so a foreign insert in it used to go unmentioned. The
  columns are new in `.foreign_regions.tsv`, and scores and calls do not change. These
  matches can rest on a single hash; see `docs/usage.md`.
- `parse` warns, on the terminal and in `.summary.txt`, when the largest organism got
  most of its bases through a lowered `--min_donor_identity`. `docs/usage.md` and
  `--help` now describe what low values do, with figures from the example assembly.
- `docs/usage.md` gives the measured cost of `classify` against GTDB R226
  representatives: about 2.5-3.5 minutes per region and 5 GB of memory.
- `tests/eval/render_example_tables.py` regenerates the README's example tables from a
  real parse output, so they can be refreshed when the outputs change.

### Fixed
- The error when no alignment subject matches the metadata now names the usual cause,
  metadata for a different database, and the options that address it. `screen` with a
  differently named `--fast_database` adds a hint to use `--fast_metadata`. Both used
  to suggest only `--do_not_split_id`, which does not help in that case.
- Retired NCBI taxids resolve to their replacements. `download taxdump` now extracts
  `merged.dmp`, and `parse --taxdump` and `uniref_metadata --taxdump` read it when
  present. An existing taxdump directory without the file behaves as before.
- `screen` with a reduced `--fast_database` names an insertion's donor from the full
  database. It used to keep the cluster representative: on the example assembly
  `AMPC_YEREN` at 57% identity instead of `AMPC_ECOLI` at 100%. The sensitive pass now
  also re-aligns identified insertions and the host genes they interrupt, which takes
  somewhat longer (about 30 s instead of 7 s on the example).
- `classify` takes the host genus from each contig's first assignment. With a low
  `--min_donor_identity` the largest organism could be a distant relative, and host
  matches were then labelled `foreign` and given the nucleotide bonus.
- `classify` exits 1 when `--input`/`--basename` match no parse output. A mistyped
  basename used to exit 0 with a warning that no regions were found, and that warning
  named the deprecated `--composition_scan`.
- `classify` reports a damaged or incomplete sourmash database as unreadable and names
  it. It used to print a traceback and suggest a `--ksize`/`--scaled` mismatch.
- The report's nucleotide-layer column labelled "containment" is now "fraction of
  reference", which is what it shows (`f_match`).

### Changed
- `classify` calls a foreign best match `weak` when it shares less than `--min_foreign_bp`
  bp with the region (default 3000), and gives it no score bonus. `screen` forwards the
  option. Matches of one or two hashes used to lift native regions from `low` to
  `medium` when the host genus was missing from the database. `.region_taxonomy.tsv` has
  a new `match_bp` column, and `classify` warns when no region matched the host genus.
  Scores can fall for regions with such a match; see `docs/usage.md`.
- Per-contig outputs list contigs in name order rather than in the order they first
  appear in the alignment, and `.calls.tsv` breaks ties at one start coordinate by the
  rest of the row. Row order therefore no longer depends on DIAMOND's output order, so
  repeated runs of one input give byte-identical files. The content of the rows is
  unchanged; only their order differs from earlier versions.

## [1.10.1] - 2026-11-04

### Fixed
- `build` now verifies that a gzip input decompresses to its end-of-stream marker
  before running `diamond makedb`. DIAMOND stops silently at the end of a truncated
  archive, so an interrupted download previously gave exit 0 and a database holding a
  fraction of the sequences.
- `parse` rejects an alignment file that appears truncated: a row whose gapped query
  and subject sequences differ in length, a final line that is not newline-terminated,
  or a truncated gzip alignment. Previously a file cut inside its last column was
  accepted. An alignment with no rows now produces a warning.
- `parse` no longer depends on the row order of the alignment file. DIAMOND's output order
  varies between runs, and exactly tied organism candidates (for example strains with
  identical hits) were resolved by it, so the reported strain could change between runs of
  the same input. Ties now resolve by lowest taxid. The host codon-usage sample (capped at
  200,000 codons) is also taken in coordinate order, so `ins.tsv` `codon_bias` is stable;
  its values change slightly on assemblies larger than the cap. No call, assignment or
  confidence changed on the example assembly.
- Unusable inputs now fail with a one-line error instead of a traceback: a metadata file
  that is not UniProt flat-file or SQLite format, a truncated or corrupt `.dat.gz` (in
  both `parse` and `metadata`), and a `--query` that is binary, not FASTA, or truncated.
- `parse --query` now warns when the contigs in the alignment are not in the query FASTA
  (naming examples), and warns when the query FASTA holds no sequences. Previously a
  `--query` that was not the aligned assembly was accepted silently and the composition
  signals for the insertions were simply missing.
- `align` now names zero-length FASTA records (a header with no sequence) before running
  DIAMOND, which otherwise stops with only "Missing fields in input line". The records
  can be anywhere in the file, so the check streams the whole query.
- The region-benchmark builder reads the real IslandPick CSV instead of the macOS
  AppleDouble file packed ahead of it in the archive (it failed with
  `UnicodeDecodeError`), and downloads the archive with certificate checking on (it
  used `curl -k`).

### Changed
- Documentation audit. The install commands now work on a clean system: they name
  the conda channels, activate the environment, pin Python to a version CI tests, and
  install the extras from the clone, since Alienist is not on PyPI. Corrected the
  claim that a protein assembly is accepted (`align` needs nucleotides), what
  `download --build` produces for UniRef (`.dmnd` as well as `.tsv`), how an unresolved
  family is compared, the report's contents, the scope of `calibrate`, and the sort
  order of `.calls.tsv`. Documented this release's input checks and the taxid
  tie-break. The example screenshots in the README are regenerated from a current run.
  Help text: `parse` no longer misspells "foreign", and `uniprot_to_sqlite --input` no
  longer describes its input as DIAMOND output.
- `parse.build_assignment_outputs` and `parse.detect_insertions_deletions` are split
  into named helpers: per-winner summary, conflict row and conflict features, the
  foreign flag and sequence signals of an identified insert, and per-alignment gap
  classification, donor search, window identity and compositional signals. Extraction
  only: outputs are byte-identical on the example assembly and the benchmark cases.
  Cyclomatic complexity falls from 52 and 38 to at most 14 (the donor search). Tests
  now cover the conflict skip for an unresolved family and the foreign flag for a
  taxid absent from the taxdump, which no test exercised.
- Calibration re-validated for 1.10.0 (no value changed). The region benchmark was
  rebuilt from scratch against the current Swiss-Prot release (948 labelled regions,
  140 true); 1.9.0 and 1.10.0 give identical region-level labelled data on the same
  alignments, and the search's proposal (taxonomy 0.8 / composition 0.2) is worse at
  both call thresholds. See `docs/2026-11-02-recalibration.md`.

### Added
- A manually triggered `Release` workflow (`.github/workflows/release.yml`) that
  tags a released commit `v<version>` (annotated, "Alienist <version>") and
  publishes its GitHub release. It refuses a commit that is not on `main`, whose
  `pyproject.toml`, `alienist/__init__.py` or changelog does not name the
  version, or whose tag already exists. Release notes come from
  `docs/releases/v<version>.md` when present, else from the changelog section.

## [1.10.0] - 2026-11-01

Two audits: the 2026-10-28 function audit (gap and SWOT analysis, 30 findings) and
the 2026-11-01 pipeline audit (an end-to-end run on real Swiss-Prot, a contract check
between stages, and a review of the first round's fixes; 24 findings, including two
regressions from the first round). Minor version: new options, a changed `screen`
default, a new calibratable parameter (`gc_min_host_length`), and several fixes that
change output.
`_calibration.json` is not re-derived in this release; re-run `alienist calibrate`
on the benchmark, since the composition signal, the threshold choice and the
family calls it rests on have changed.

### Added

- `screen --fast_metadata` and `parse --extra_metadata` (audit H4). The documented
  `screen --fast_database uniref90.dmnd` next to UniProt metadata could not work:
  a UniRef database names its proteins `UniRef90_*`, and one metadata file served
  both passes, so the fast-pass parse found none of its subjects and `screen`
  exited 1 (with UniRef metadata instead, it exited 0 but dropped every
  sensitive-pass donor). The fast pass is now parsed with `--fast_metadata`, and
  the final parse reads both files through `--extra_metadata`, which fills in only
  the IDs the main metadata lacks. README and usage examples updated.
- `download uniref90|uniref50 --build` also builds the DIAMOND database
  (`<name>.dmnd`), which the docs already promised (audit L11), and its next-step
  hint shows the `screen --fast_database/--fast_metadata` command.

### Changed

- `calibrate` / `evaluate` report the area under the precision-recall curve as
  the step-wise average precision, in threshold order (audit A5). The points were
  sorted lexicographically and integrated with the trapezoid rule; the PR curve is
  not monotone in recall, so at a repeated recall the segment was always taken
  from the lowest precision and the area below the smallest recall was dropped
  (0.375 reported for a set whose average precision is 0.833). The markdown
  label reads "PR average precision". The value is `None` with no positives.
- `calibrate` chooses `confidence_high` as the middle of the max-F1 plateau
  rather than its lowest threshold (one grid step above the highest negative, the
  least possible margin), and `confidence_medium`, when the recall target is
  already met at the high cut, as the midpoint between the highest-scoring
  negative and the high cut instead of the constant `high - 0.2`, which landed
  below every negative on a separable set (audit A6). The shipped
  `_calibration.json` is not re-derived here; re-run `calibrate` on the benchmark
  to pick up the new choice.
- A ROC AUC is `None` ("undefined") when the labelled set holds a single class
  (audit A7); it was reported as 1.0 for an all-positive set.
- `evaluate` refuses a truth file that names no contig on a multi-contig case
  (audit A8) instead of keying every truth locus to the contig of the first
  `.ins.tsv` row, which silently scored recall 0 and all false positives whenever
  that row sat on another contig. A single-contig case still takes the fallback.
- An identified insertion's composition signals are measured against the contig
  WITHOUT the insert (audit A4). The host sequence passed to the GC and
  tetranucleotide comparison was the whole contig, insert included, so the insert
  shaped its own background: the host GC, the host tetranucleotide profile and the
  chunk null all contained it, which deflated the signal most on short contigs and
  large islands (a 5 kb insert in a 200 kb contig scored z 0.07 against itself,
  0.52 against the rest of the contig). Same leave-one-out principle the
  composition scan already applies per window. `host_gc` and `gc_deviation` in
  `.ins.tsv` move accordingly (goldens regenerated; the confidence of the golden
  cases is unchanged because their GC deviation already saturated the signal).
- The workflow is one job definition instead of four. It runs on the minimum
  (3.12) and newest (3.13) supported Python; each run lints with ruff and runs
  the whole suite with DIAMOND and sourmash installed, and the 3.12 run builds
  the wheel and smoke-tests the installed package. The former no-DIAMOND test
  job, lint job, package job and integration job each paid for their own
  checkout and setup and together exercised less (the newest Python never saw
  the DIAMOND or sourmash paths). The coverage floor is the integration job's 75.

### Fixed

- A repeated `--sourmash_db` keeps every database (audit H5). The dispatcher
  allows repeating it, but `classify` and `screen` stored only the last
  occurrence, so `--sourmash_db gtdb.zip --sourmash_db viruses.zip` silently
  searched only the viral database (and never checked the first path exists).
- UniRef metadata built without a taxdump no longer makes every organism its own
  family (audit H6). The lineage was written as just the organism name, which
  `parse` read positionally as a family, so *E. coli* and *E. coli* K-12 were
  two families and the host's own strain a confident foreign donor. An unknown
  lineage is now written empty and the `family`/`genus` columns blank (they are
  always written), so nothing is called foreign by family without a taxdump; the
  warning says so. The same applies to a cluster whose taxid is missing from the
  taxdump.
- `screen` no longer under-samples its fast pass (audit H1). The fast pass kept
  at most 25 target proteins per 50 kb tile, fewer than the tile has genes, so a
  protein family with many near-identical database members took every slot. On
  the example assembly the Swiss-Prot Cry toxins left 33 Francisella hits on
  contig 019 instead of 214; Bacillus became the contig's host and the whole
  150 kb Francisella contig was flagged as a foreign contaminant contig. The
  default `--fast_max_target_seqs` now scales with the tile, 4 targets per kb
  (200 for the 50 kb auto tile; with tiling off, 4 per kb of the longest contig),
  at no measurable alignment cost. An explicit value still wins. The opt-in
  real-data suite now runs `screen` and asserts contig 019 keeps its host.
- A donor whose family is unresolved is foreign again when its lineage truly
  diverges from the host's (audit H2, a regression from the A1 fix above). The
  unresolved-family placeholder was treated as never a mismatch, so a UniRef
  cluster resolved only to the class Bacilli inside an *E. coli* gene (a split at
  the phylum) was called native and dropped from the foreign regions.
  `families_differ` now decides from the lineages when either family is
  unresolved: different when they diverge, not when one is an ancestor of the
  other. Applies to the insertion call and to whole-contig detection.
- Whole-contig foreign detection compares against the largest resolved family
  (audit H3). In a UniRef50 run the placeholder could pool enough clusters to
  become the "genome family", after which no contig ever differed from it.
- `classify` refreshes `.summary.txt` and the `.run_info.json` counts after it
  re-scores `.foreign_regions.tsv` (audit M1). A region lifted to medium by the
  nucleotide layer was counted in the report but not in the summary ("0 of 1") or
  `run_info`. `run_info` also records the nucleotide-layer databases.
- A rerun of `parse` into the same folder removes this basename's optional
  outputs it does not write this time, and any `.region_taxonomy.tsv` from the
  previous parse (audit M2). `report` and `classify` used to read an old
  `.foreign_regions.tsv` or `.composition.tsv` next to the new `.ins.tsv`.
- A `.gz` output name is written gzip by `align` and `uniref_metadata`, and a
  gzipped `.tsv.gz`/`.txt.gz` metadata file is detected as TSV (audit M3). All
  three crashed one stage later (`BadGzipFile`, or the `.dat` parser).
- `classify` reads a gzipped query, which `screen` forwards (audit M4).
- `classify` sketches two copies of an element in opposite orientations once
  (audit M5); sourmash hashes canonical k-mers, so they shared an md5 and
  `multigather -U` still aborted the run after the identical-copy fix.
- `screen` forwards `--min_region_len` and `--merge_gap` to `classify` (audit
  M6); the 2 kb default skips most single-gene insertions.
- `report` leaves an undefined taxonomic distance off the confidence plot
  instead of drawing it at 0, which read as an identical lineage (L1).
- `screen` keeps sensitive-pass hits lying inside an insertion region (a hit to
  the host's own protein inside the insert used to be dropped as a duplicate)
  and drops flank hits the fast pass already covered whatever their subject is
  called, which also catches flank genes found under UniProt IDs after a UniRef
  fast pass (L2).
- `download` does not resume a partial whose record holds no upstream identity
  (the HEAD request failed when it started) against an upstream it can now
  check (L3).
- `--composition_zthreshold` is compared with each window's max |z| under every
  `--composition_score`; under `dias` it was rounded onto the 0-3 point scale, so
  2.5 admitted |z| 2.1 and values below 1 disabled the gate (L4).
- An insertion's GC deviation needs at least `gc_min_host_length` (400 bp, new
  calibratable parameter) of host once the insert is excised: 80 bp of host read
  |deviation| >= 0.10 on 7.8 % of native inserts, enough for a spurious
  "suspect" call; 400 bp reads it on 0.03 % (L5).
- A gzipped copy of an alignment keeps its provenance: `run_info` compared the
  sidecar's checksum with the compressed bytes and called it stale (L6).
- `calibrate --write_calibration` warns when the user calibration overlay also
  sets a written key, since the overlay is loaded last and wins (L7).
- `download --build` can be rerun: up-to-date build steps are skipped (`--force`
  rebuilds), and `metadata` builds into a temporary file renamed on success, so
  an interrupted build leaves no partial `.sql` (L8).
- A phage match is foreign even when no host genus can be read (L9).
- `parse --emit_ins_regions` writes each insertion span once; a span reported by
  two host HSPs was re-aligned twice by `screen` (L10).
- `evaluate` reports a case whose truth it cannot read and carries on with the
  others, exiting 1, instead of stopping the whole benchmark (L12).
- The composition scan scales to large assemblies (audit P1). The leave-one-out
  robust z recomputed the median and MAD from scratch for every window,
  O(n^2 log n): 21 s for 8,000 windows (a 20 Mb assembly at the default step) and
  about a day for 1 Gb. The leave-one-out median is now read off a single sorted
  array, and the MAD off the deviations sorted once per distinct median (there are
  at most three), O(n log n): 0.1 s for 40,000 windows. The arithmetic is the
  same, so every z-score is bit-identical and the goldens are unchanged by it.
- `classify` decides the host relation of a classified region by genus, not by
  any shared word (audit A3). The old rule called a taxon "host" when its name
  shared any token longer than three characters with the host organism's, with
  no stop-list, so `subsp.` or `strain` in a *Francisella tularensis subsp.
  holarctica (strain LVS)* host made *Bacillus subtilis subsp. subtilis* and
  *Salmonella enterica strain LT2* "host"; the `region_nucleotide_bonus` then
  never fired. The genus is now the first name token that is not an accession,
  a rank/qualifier word or a viral word, and a different genus is foreign. A
  phage or virus match is foreign whatever genus its name carries: phage are
  named after their host (*Escherichia phage Lambda*), so the prophage case the
  viral database exists for could never be called foreign before. A name with no
  recognisable genus is undetermined (blank) rather than foreign.
- `classify` no longer fails when two flagged regions have the same sequence
  (audit B5): two copies of one IS element sketch to the same md5, and
  `sourmash multigather -U` names its outputs by md5 and refuses to overwrite.
  A duplicate sequence is sketched once and its result shared.
- `classify` resolves `--sourmash_db` paths to absolute before running sourmash
  in its temporary working directory (audit B6); a relative path passed the
  existence check and then failed inside sourmash after sketching.
- `download` no longer continues a partial file with the bytes of a different
  upstream file (audit B1). The UniProt files live under a rolling
  `current_release` tree; a `.part` left from one release was resumed against the
  next with a plain Range request, the server answered 206, and the size check
  passed, so a corrupt gzip of exactly the expected size was saved with a
  provenance sidecar. A transfer now records the upstream identity (ETag,
  Last-Modified, size, URL) in `<file>.part.json`; before a resume the upstream
  is HEADed and a partial whose record disagrees, has no record (an older
  alienist) or is larger than the upstream is discarded and fetched afresh. The
  stdlib path also sends `If-Range`, so the server itself refuses a stale
  append. The final `.provenance.json` records the ETag and Last-Modified.
- A partial download can no longer wedge every later run (audit B2). A complete
  `.part` (a kill between the end of the transfer and the rename) produced HTTP
  416 on each resume attempt until deleted by hand; it is now verified and
  renamed, and a 416 from the server discards the partial and restarts. A
  `.part` that fails its checksum is removed instead of being resumed, and
  re-hashed, on every run. `curl` is invoked with `--retry 5`.
- UniRef metadata no longer produces false cross-family calls without a taxdump
  at parse time (audit A1). `uniref_metadata` wrote a leaf-inclusive lineage
  (`...;Escherichia;Escherichia coli`) while `parse` reads family and genus
  positionally from the last two entries, the UniProt OC convention that ends at
  the genus; two clusters of one species (E. coli vs E. coli K-12) therefore sat
  in different "families". The lineage now ends at the genus, and the TSV gains
  `family`/`genus` columns resolved by true rank, which `parse` prefers over the
  positional guess (optional columns; an existing TSV without them still loads).
  A cluster whose common taxon sits above the family is reported as unresolved
  (`no_fam`); whether it differs from the host's family is then decided from the
  lineages (see the entry on unresolved families above).
- `taxonomic_distance` treats an ancestor/descendant pair, or an empty lineage,
  as no evidence (`None`, the signal is dropped and the remaining weights
  renormalised) instead of scoring the depth difference as distance (audit A2):
  a donor resolved only to a phylum scored 0.67 against a six-rank host and was
  reported as a distant donor in `taxonomic_distance`, the insertion confidence
  and the foreign-region features, even though it may be the host's own lineage,
  unresolved. A lineage that truly diverges is scored as before. The `.ins.tsv`
  `taxonomic_distance` cell is blank rather than `None` when it is dropped.
  Golden outputs are byte-identical (their lineages all diverge or match).
- `screen` and `parse --query` accept a gzipped query FASTA, as `align` always
  did (audit B3); they opened it in text mode and died with a
  `UnicodeDecodeError`, in `screen` only after the whole fast pass had run.
- A duplicate `entry_name` in a UniProt `.dat` is a clean `MetadataError`
  (audit B4); the loader returned the integer 1, which `parse` then took for the
  metadata and died on with a `TypeError` traceback.
- `align --sensitivity fast` passes DIAMOND's `--fast` flag (audit B7). It was
  treated as the unflagged default, so `screen`'s fast pass ran in DIAMOND's
  default mode while its sidecar recorded "fast".
- `screen` drops sensitive-pass hits that duplicate fast-pass hits over the
  padded flanks (audit B8): the regions are re-aligned with `--region_padding`
  of context, so the flanking genes came back a second time and `parse`
  counted them twice.
- `screen -d mydb` resolves the implicit `.dmnd` suffix like `align` does
  (audit B9); a bare `>` FASTA header is reported with its line number instead
  of an `IndexError` traceback under `--tile` (audit B10); a failure while
  writing the tiling temp file removes it (audit B11).
- `get_seq2_content_ranges_in_seq1_gaps` applies the same end adjustment for a
  base coordinate of 0 as for any other (audit B12); the report's confidence
  bands, caption and composition q-value highlight read the calibrated
  thresholds instead of hard-coded 0.66 / 0.40 / 0.05 (audit B13);
  `--composition_zthreshold` is no longer compared with the DIAS point score
  under `--composition_score dias` (B14; see the max-|z| entry above).
- `overlaps_any` takes precomputed interval ends, so the composition scan's
  window-versus-protein tests are the O(log n) bisect the docstring claimed and
  not a per-probe O(n) list rebuild (audit P2); `metadata` indexes
  `uniprot.entry_name` after the bulk load, so `parse`'s subject-ID join no
  longer scans the whole (TrEMBL-sized) table (audit P3). The merged alignment's
  provenance sidecar in `screen` is written atomically like every other sidecar.

## [1.9.0] - 2026-10-21

### Removed
- CI is reduced to the jobs that gate a merge: tests on Python 3.13, the DIAMOND
  integration run on 3.12, ruff, and the wheel smoke test, on pull requests only.
  The macOS job, the advisory mypy job and the run on every push to main are
  gone; a run bills about 4 minutes instead of 21.
- Support for Python 3.10 and 3.11. The package now requires Python 3.12 or
  later (`requires-python`), and CI tests 3.12 and 3.13. The tarfile extraction
  fallback for interpreters without the `filter` argument is gone with it.

### Changed
- A flanking direct repeat counts as a target-site duplication for the
  foreign-region caller (the `tsd` column and `region_tsd_bonus`) only from a new
  calibratable minimum length, `tsd_min_length` (default 5 bp). Shorter repeats are
  still reported in `.ins.tsv` (`flank_direct_repeat`). Measured over 380,000
  random spans of the calibration-benchmark genomes, a 3 bp flanking repeat arises
  by chance in about 1 insert in 40, 4 bp in 1 in 120 and 5 bp in 1 in 380, so
  the former 3 bp minimum handed the bonus to chance repeats (audit finding F19).
  The benchmark's labelled regions carry no repeat, so its precision and recall
  are unchanged; `run_info.json` now lists the new parameter.
- `parse.main` is split into named stage functions (`validate_inputs`,
  `load_taxonomy`, `load_query_sequences`, `assign_contigs`,
  `print_identified_insertions`, `build_host_codon_reference`,
  `run_composition_scan`, `add_foreign_contig_features`, `write_foreign_regions`,
  `write_calls`, `alignment_provenance`, `write_run_info` and the small writers),
  leaving a 150-line orchestrator. McCabe complexity of `main` drops from 79 to
  16. Output-neutral: goldens byte-identical, and a two-thread re-parse of the
  real example against main gives identical files and terminal output. The only
  visible difference is on an error path: all input paths are checked before the
  taxonomy is loaded, so a missing database no longer waits for the taxdump load.

### Fixed
- Robust z-scores can no longer overflow to infinity. A leave-one-out scale that
  is tiny relative to the data (a spread of 1e-311 between two values) is now
  treated as numerical noise like an exact zero, and a deviation too large for
  the division (1e308 over 1e-8) is reported with the largest finite z rather
  than `inf`. Found by the property tests; unreachable on real GC fractions, so
  goldens and outputs are unchanged.

## [1.8.0] - 2026-10-19

### Changed
- `screen` forwards `--expected_ident`, `--min_donor_identity` and
  `--min_ins_del_size` to its fast-pass parse as well as to the final one. The
  fast-pass parse exists only to emit the unidentified-insertion regions the
  sensitive pass re-aligns, and these three options decide which regions those
  are; they were applied to the final analysis only, so the sensitive pass was
  targeted at regions chosen with parse's defaults whatever the user asked for.
  Runs that leave the three at their defaults are unchanged.

- The DIAMOND-gated tests run DIAMOND with two threads instead of every core,
  and the suite has a per-test timeout (`timeout = 600`): under host load a
  `diamond blastx` stalled in its thread join and hung the suite until killed.
- **`--threads` works on macOS.** Per-contig assignment used to fall back to
  sequential there, with the flag silently ignored, because spawn workers could
  not see `parse`'s module globals. Those globals are gone, so workers now
  receive an explicit `ParseContext` and macOS uses spawn while Linux keeps
  fork. Output is byte-identical across start methods and thread counts,
  verified on a 22-contig benchmark case. The gain is modest and saturates
  early: about 1.5x, reached at `--threads 2`, because one long contig bounds
  the run. Values above 4 added serialisation cost without further gain in
  measurement, so raising `--threads` past a handful is not useful here.
- The worker pool sends its context once per worker via an initializer instead
  of once per task. `Pool` pickles every task's arguments, so with the context
  in the argument tuple and `chunksize=1` it was serialised once per contig --
  52.7 MB per task on the Francisella benchmark case. This affects the Linux
  fork path as much as the new macOS one.
- `run_info.json`'s `execution_mode` now reads `fork xN` or `spawn xN` rather
  than always `fork xN`.

### Fixed
- Numeric command-line options are range-checked. Every `type=int`/`type=float`
  option accepted any value: `--composition_step 0` crashed inside the
  composition scan with a bare `ValueError`, a negative step with an
  `IndexError`, `--threads 0` silently ran sequentially, and `--composition_fdr
  1.5` or `--expected_ident 150` were taken at face value. The shared validators
  in `cli_args` (positive/non-negative integers, percent, unit interval) now
  reject these at the command line with a message naming the option, across
  `parse`, `screen`, `align`, `build`, `cluster`, `download` and `classify`.
  `composition_anomalies` also guards its own window/step arguments.
- Identical values no longer produce spurious robust z-scores. When the MAD is
  zero the estimator falls back to the standard deviation, and for four copies
  of a value such as 699051.512... the mean differs from them in the last bit;
  that rounding noise became a scale of about 1e-10 and z-scores of order 1 on
  constant input. A spread below a relative epsilon is now treated as zero.
  Found by a property-based test; affects the composition scan and the
  tetranucleotide z on low-complexity windows.
- `_robust_location_scale` keeps the median as the location when the fallback
  spread is numerical noise. The mean of three copies of a value can differ from
  it by one ulp, so a spread-free input reported a location that was not one of
  its values. Found by the property test; z-scores are unchanged (zero either way).

- Calibration files are validated. The loader silently dropped unknown keys (a
  misspelt parameter looked applied), accepted `NaN`/`Infinity`, and raised an
  uncaught `AttributeError` when the file's top level was not an object. It now
  warns on each of these, and after overlaying checks the combined parameters
  (`validate_calibration`): a non-positive weight sum, a zero saturate, a
  `medium` threshold above `high`, or an out-of-range FDR resets the offending
  key to its default with a warning instead of producing silently wrong scores.
  `calibrate` refuses to write a file that would fail these checks.
- `insertion_confidence` no longer divides by zero when every present signal
  carries zero weight or a saturate parameter is zero; the signal is dropped
  instead.
- An insert consisting only of ambiguous bases (an assembly gap) no longer gets
  a GC deviation of `0 - host_gc`; the GC signal is left absent and drops out of
  the confidence blend.
- `tetranucleotide_zscore` uses the same robust-scale estimator as the
  composition scan: when the MAD of the host chunk distances is zero it falls
  back to their standard deviation, so an atypical insert on a host whose chunks
  are mostly identical is scored rather than returned as 0. Golden fixtures and
  a controlled re-parse of the benchmark cases are unchanged.
- The TSV metadata loader no longer crashes on a short row. The `id` and
  `organism_classification` fields were read before the guarded block, so when
  `id` was not the first column a row with fewer fields raised an uncaught
  `IndexError` and aborted the run. Every positional read is now guarded, short
  rows are counted in the existing "malformed" warning, blank lines are skipped
  silently, and the file handle is closed if parsing raises.
- The SQLite metadata loader closes its connection when the query raises (a
  corrupt or non-SQLite file), instead of leaking the handle behind the error.
- Output files are written atomically. `parse` wrote its nine outputs in place,
  `align` and `download` their provenance sidecars, and `screen` its merged
  alignment, so an interrupted run left a truncated TSV or a half-merged
  alignment that a later `report`, `classify` or re-parse read as complete.
  Every such write now goes through `global_functions.atomic_write` (a
  temporary file in the same directory moved into place on success and removed
  on failure); a previous complete output is left untouched if the new run
  fails. Output content is unchanged.
- A failure inside the per-contig organism assignment now names the contig. A
  worker exception was re-raised out of the pool as the bare original error, so
  with many contigs there was no way to tell which one had failed; the
  sequential path behaved the same. Both paths wrap the failure in
  `ContigAssignmentError` (the original kept as the cause). Ctrl-C during the
  parallel phase terminates the workers and exits with status 130 instead of a
  traceback.
- `screen` applies `--keep_intermediate` on failure too. The work directory was
  removed only after a successful run, so every failed run left it behind.
  It is now removed on failure unless `--keep_intermediate` is given, and a
  message says so. When the fast pass emits regions but none can be extracted
  from the query FASTA (contig names or coordinates do not match), `screen`
  warns instead of silently skipping the sensitive pass.
- `run_info.json` says whether the alignment provenance it records belongs to
  the alignment that was parsed. The `.align_info.json` sidecar `align` writes
  was ingested without comparison, so a sidecar left over from an earlier run
  (the alignment regenerated after it) recorded a DIAMOND command and version
  that described a different file, and a missing or corrupt sidecar was recorded
  as `null` without a word. A new `alignment_provenance_status` field
  (`matched`/`stale`/`absent`/`unreadable`/`unverified`) and a `_detail` string
  are written; `stale` and `unreadable` warn on stderr.
- `screen` writes a provenance sidecar for its merged alignment, referencing the
  sidecars of the fast and (when it ran) sensitive passes. The final parse looked
  for `merged.blast.align_info.json`, which nothing wrote, so every `screen`
  run's `run_info.json` carried `alignment_provenance: null`.
- `download` checks an already-present file before skipping it. A file that had
  been truncated or replaced after it was saved was reported as "already
  present" and used; its size is now compared with the one recorded in its own
  `.provenance.json` sidecar and it is re-fetched on a mismatch (a file without
  a sidecar is accepted as before). A registry entry may carry an expected
  SHA-256, verified before the file is moved into place; none does today, since
  the UniProt files live under a rolling release path, but a pinned mirror can
  use the slot. The retry, range-ignored restart, truncated-transfer, `--force`,
  external-downloader failure, taxdump extraction, `--build` dispatch and
  `main` paths are now covered by tests (module coverage 52% to 95%).
- The HTML report escapes names inside its Plotly figures. The tables already
  escaped organism, protein and contig names, but hover text, category axis
  labels, tick labels and hover data in the four figures were built from the raw
  strings, and Plotly renders those as HTML in the browser; a FASTA header or
  metadata entry carrying markup was injected into the tooltip. The page source
  did not show this, because Plotly's export encodes `<` in the embedded JSON.
- Documentation matches the command line. Thirty-four options were declared by
  the subcommands but mentioned nowhere in `README.md` or `docs/usage.md`
  (among them `align`'s DIAMOND pass-through settings, `screen`'s per-pass
  sensitivity and `--region_padding`, `cluster`'s `--db`/`--method`,
  `classify`'s `--merge_gap`/`--min_region_len`, and the `--json_output` of
  `calibrate`/`evaluate`); `docs/usage.md` now describes each. The `parse`
  threading note no longer says the workers are forked (that is the Linux path;
  macOS uses spawn) and states the measured gain. The README's test-marker table
  listed a `linux_only` marker that does not exist and omitted `slow`. A test
  runs every subcommand's `--help` and fails when an option is undocumented.
- The synthetic test DNA is four-letter. `tests/_synth.random_dna` chose the base
  within the GC/AT pair from the low bit of a power-of-two-modulus LCG after two
  steps; that bit has period two, so the choice was constant and every
  "random" sequence contained only A/G or only C/T. In that alphabet chance
  direct repeats are common, so five golden fixtures carried spurious 3 bp
  target-site duplications and the region TSD bonus (a confidence of 0.9333
  where the TSD-free value is 0.8333). The base is now drawn from a high bit;
  the goldens are regenerated and the planted-TSD fixture is unchanged. Test
  data only; no change to the package.
- The advisory mypy job actually checks the package. The `python_version = "3.10"`
  pin shipped in 1.7.3 applied to third-party stubs as well, so on Python 3.12
  mypy hit a syntax error inside numpy's stubs and stopped with "errors prevented
  further checking" -- meaning none of `alienist` was checked. Because the job is
  advisory this read as a pass. The pin is removed, the job now installs the
  package so mypy sees real dependency stubs, and it emits a warning annotation
  if mypy ever stops early again. Found by running the suite in a Linux container
  while GitHub Actions was unavailable.

### Added
- Property-based tests (`tests/test_properties.py`, hypothesis) for the pure
  statistics: Benjamini-Hochberg bounds and monotonicity, robust z finiteness,
  insertion-confidence bounds and label/threshold consistency, GC fraction,
  `union_bp` and `overlaps_any` invariants, and the composition scan on
  arbitrary positive window/step. `hypothesis` and `pytest-timeout` join the
  `test` extra.

## [1.7.3] - 2026-08-29

A correctness fix, a typing guardrail, and the test-quality work the post-v1.7.0
audit listed. Output-neutral throughout: the golden fixtures are byte-identical
and `evaluate` over the five benchmark cases produces identical results.

### Fixed
- `evaluate`'s `min_overlap` is honoured by all three metrics. `composition_metrics`
  and `region_taxonomy_metrics` accepted the parameter and ignored it, so a caller
  asking for a stricter match silently got the loosest one. All three now share one
  overlap rule. **Output is unchanged**: every call site uses the default of 1, and
  at 1 the bp rule is exactly equivalent to the any-overlap test those functions
  used, verified by an exhaustive coordinate sweep and by an identical `evaluate`
  run over all five benchmark cases. (An earlier note in the source predicted this
  change would move the numbers; that was wrong.)

### Added
- `alienist/types.py` declares the three dict shapes that cross module
  boundaries (`DiamondHit`, `RegionFeature`, `MergedRegion`). The data model is
  dict-of-dict, where a misspelled key does not raise but produces a blank TSV
  column. These are annotations only -- nothing constructs or validates them at
  run time -- and the pure layer (`regions.py`, the interval and statistics
  helpers) carries signatures.
- An advisory `types` CI job runs mypy. It is `continue-on-error` by design: a
  clean bill of health across 189 largely untyped functions was explicitly out
  of scope, and the job exists to surface a misspelled key, not to gate merges.
  The package currently type-checks clean, so any new finding is signal.

### Tests
- `classify.main()` is covered. Every previous `classify` test called
  `classify_regions`/`backfill_foreign_regions` directly, leaving the ROI
  assembly, host-token derivation, result writing and backfill wiring
  unexercised.
- `screen`'s second alignment pass is reachable from a test.
  `--sensitive_sensitivity` and `--sensitive_max_target_seqs` were built inline
  in `main()` and had no coverage; the command line now comes from a pure
  `pass2_align_args`, mirroring `pass1_align_args`.
- Six assertions that searched a whole output file or HTML page for a bare
  string now assert on a named column or section. One of them was matching the
  fixture's organism, which is literally called "Host organism", so it could not
  distinguish the donor field from the target field. Converting the first of
  them immediately falsified an assumption about the `foreign_insertion` value.
- The tiled-alignment test compares its de-duplicated coordinates against the
  untiled run for the same genome instead of against a hand-written window, so a
  remap off by a tile offset or overlap now fails.
- `calibrate`'s `chosen_thresholds` assertion checks that the thresholds
  separate the labelled foreign row from the labelled negative, rather than that
  the field is not `None`.
- The TSV metadata header and three lineages, previously hand-written at about
  twenty sites in seven modules, are defined once in `tests/_synth.py`.
- The terminal summary reports which optional gates (DIAMOND, sourmash, plotly,
  real Swiss-Prot, fork) were present, so a green run no longer hides that a
  capability was never exercised.

## [1.7.2] - 2026-08-28

Completes the `parse.main()` decomposition. `main()` is now 574 lines at
cyclomatic complexity 75, from 1416 lines at complexity 190 before this work.

### Output changes
- **Donor ties are broken deterministically.** Two strains of one protein
  routinely align identically over a short insert. The winner used to be
  whichever candidate the scan reached first, so the reported donor flipped when
  the candidate search was bounded on the left for performance in 1.7.1 (on the
  benchmark: `HSLU_FRATN` -> `HSLU_FRATW`). Ties now resolve on
  (identity, bitscore) then the lexicographically smaller subject ID. Only the
  named strain changes -- coordinates, family, genus, confidence and the call are
  unaffected.

### Changed
- Seven further seams extracted from `main()`: `detect_metadata_format`,
  `collect_subject_ids`, `load_metadata` plus three per-format loaders,
  `parse_diamond_hits`, `render_run_summary`, `build_assignment_outputs` and
  `detect_insertions_deletions`.
- `build_assignment_outputs` splits computation from writing. Four structures the
  rest of the pipeline depends on -- per-contig host info and extent, the
  genome-level family roll-up, and the foreign-region caller's candidate features
  -- were previously computed as a side effect of writing three TSVs, so nothing
  downstream could be reached without producing files.
- Three more CLI exit codes returned from library-depth logic are replaced by
  exceptions (`MetadataError`, `DiamondFormatError`) that `main()` converts once.
- `parse_diamond_hits`' warning cap was a hard-coded local shadowing what is now
  a parameter.

### Testing
- 27 new tests reaching logic that previously required a full end-to-end run,
  including the `.dat` metadata loader, which had none: the suite only ever fed
  `.dat` to `uniprot_to_sqlite` and handed `parse` the resulting `.sql`.
- A golden scenario with tied donors, plus a direct order-independence test. No
  fixture had a tie, which is why the 1.7.1 change looked neutral.

## [1.7.1] - 2026-08-28

Maintainability work following the same audit as 1.7.0. Output-neutral: a golden
characterization suite compares every file `parse` writes, byte for byte, and it
is unchanged throughout — that is the release's central claim.

### Fixed
- **`parse` output no longer depends on the worker count.** `imap_unordered`
  yields in completion order and results were stored as they arrived, so with
  `--threads > 1` the contig order in `.ins.tsv` and `.summary.txt` differed from
  the sequential path — and, being scheduling dependent, between runs. Found by
  the new `--threads 1` vs `--threads 2` equality test on its first CI run.
  Linux only; macOS falls back to sequential.
- **Six `parse` options were unreachable through `screen`**
  (`--composition_background`, `--composition_local_span`,
  `--composition_informative`, `--composition_score`, `--composition_zthreshold`,
  `--no_foreign_regions`), because `screen` hand-redeclared the forwarded set.
  They are now declared once and shared, with the forwarding list derived from
  the definitions.

### Testing
- **Golden characterization suite**: seven scenarios covering drifted
  coordinates, minus-strand donors, target-site duplications with a partial
  donor, unidentified insertions, organism conflicts and rank-aware runs. Whole
  files, not selected fields. It caught two defects during this release — a
  silent behaviour change during a lint sweep, and the worker-count bug above.
- The tautological calibration guard is replaced by an independent oracle plus a
  real `parse` -> `calibrate` contract test; several assertions that could not
  fail (help-text substrings for a default, `<= 0.35` satisfied by 0.0, a
  coverage comparison that could not distinguish "dropped" from "imputed") are
  tightened; output headers are pinned; the determinism test covers every file.
- `ruff` runs in CI. It was absent entirely, which is why the audit found unused
  imports, dead parameters and a mutable default by hand.

### Changed
- `parse.main()`'s ten module globals are replaced by an explicit `ParseContext`.
  Parse is now reentrant, the 15 `raising=False` monkeypatches (which could not
  detect a rename) are gone, and passing state explicitly is a prerequisite for
  restoring `--threads` on macOS.
- Two pure functions extracted from `main()`: `build_indices` and
  `call_foreign_regions`, the latter being the primary scientific output, which
  previously could not be exercised without writing TSVs. `main()`: 1416 -> 1334
  lines, complexity 190 -> 172.
- Two quadratic scans bounded with indices: the insertion-candidate search
  (0.24 s -> 0.6 ms on a synthetic dense contig) and the composition-window
  corroboration. Both verified equivalent to the linear form over thousands of
  random layouts.
- ~150 lines of dead code removed, one commit each; shared readers replace
  duplicated ones; 15 import shims deleted.

### Documentation
- `CLAUDE.md` described the composition scan as opt-in in two places (default-on
  since 1.5), carried a stale module size and omitted the nucleotide columns.
- The region-calibration note now states that 0.3 ships where its table shows the
  0.55 code default. Input formats moved from string literals inside `parse.py`
  to `docs/input-formats.md`.

## [1.7.0] - 2026-08-28

Correctness release following an independent audit of v1.6.0, which was itself an
audit-remediation release authored and self-reviewed by one agent. That review
found the previous release had introduced regressions of its own. Measurements
and two withdrawn claims are recorded in `docs/2026-08-28-v170-remediation.md`.

### Output changes (re-running is recommended)
- **Family and genus assigned-bp totals in `.query_conflicts.tsv` get smaller.**
  Those roll-ups concatenate ranges from several assignment iterations, which can
  overlap, and the totals were added per iteration rather than unioned, so
  overlapping stretches were counted twice. Measured across the five benchmark
  genomes: 804 bp of double-counted assignment removed (e.g. Sakai's
  *Enterobacteriaceae* 1,973,359 -> 1,973,239 bp). Every other output file is
  byte-identical on all five cases; no call, coordinate or confidence moves.
- **Tiled alignments may gain loci.** The tiled de-duplication could delete real
  alignments (below); assemblies containing the affected pattern will report more
  hits. Not measurable above DIAMOND's own run-to-run variation on the benchmark.

### Fixed
- **Tiled de-duplication deleted real alignments.** Clusters adopted the winning
  row's span as their comparison key, so a cluster walked along the contig: three
  HSPs of one subject where each overlaps its neighbour collapsed to a single row,
  though the outer two share 1 bp and are distinct loci. An ortholog family or
  tandem array hit across tiles is exactly this shape, and the loss was also
  order-dependent. Reachable by default since `screen` began tiling its fast pass.
  Clusters now keep a frozen anchor span and a row joins the cluster it overlaps
  most, with deterministic ordering.
- **`screen --threads` became a parse fork count.** The flag is a DIAMOND setting,
  but it was forwarded to `parse`, which forks that many workers after loading the
  metadata database; `screen --threads 64` could exhaust memory on a large
  database. A separate `--parse_threads` now sets the parse worker count.
- **`classify` crashed on a stray tab.** Back-population read the region TSV
  without `restkey` and wrote it with the raising `extrasaction`, so one tab in a
  free-text column raised `ValueError` after sourmash had already run. It also
  left `n_evidence` disagreeing with the re-scored `confidence`, rewrote the file
  with CRLF where parse writes LF, and skipped old-schema files silently.
- **`calibrate`'s read-only fallback caught the wrong exception** — only
  `PermissionError`, while a read-only filesystem raises bare `OSError`/`EROFS`,
  so the fallback never ran.
- **`--tile auto` discarded an explicit `--tile_overlap`**, and
  `screen --foreign_rank_threshold` accepted a typo that only failed after the
  full fast pass.
- **`report` showed nothing for a skipped checksum**, making an input above the
  5 GiB cap look as though provenance had never been enabled.

### Testing
- New `tests/conftest.py` isolates the calibration overlay. `STAT_PARAMS` is built
  at import and a user overlay wins, so `calibrate --write_calibration` on a
  read-only install silently changed the parameters every later test asserted
  against -- and would have moved the operating point under the benchmark.
- `tests/test_realdata.py` now finds a Swiss-Prot database instead of defaulting
  to one fixed path. It had not run since before v1.6.0, and it is the only suite
  asserting authentic ground truth; it passes.
- Contract tests build screen's and parse's real parsers instead of a hand-built
  namespace, and the `align --max_target_seqs` default is asserted from the parser
  rather than from help text.
- Registered pytest markers and `-ra`, so gated tests state why they skipped.

## [1.6.0] - 2026-08-17

Release-hardening from a full functionality audit (three parallel reviews of the
core engine, the pipeline/CLI surface, and release readiness). Roughly 80
findings were fixed across seven staged changes.

### Output changes (re-running is recommended)
- **Insertion coordinates are drift-free.** `.ins.tsv`, `.foreign_regions.tsv`,
  `.calls.tsv` and `.ins_regions.tsv` now all report the inserted element's true
  query span. Previously the donor search, the within-insertion identity, the
  screen ROIs and the TSD/codon-bias windows used the MSA-column frame (off by
  3 nt per upstream query gap) or the donor HSP's span (the donor gene, not the
  element), so coordinates on gapped alignments disagreed between files and a
  real target-site duplication was undetectable.
- **Large-vs-small insertion/deletion classification** uses the drift-free
  content length in nt (deletions converted from amino acids), matching the
  documented bp unit of `--min_ins_del_size`; deletions previously needed three
  times the documented size to be called large.
- **`screen` recall.** The fast pass tiles by default (`--fast_tile auto`) and
  `--fast_max_target_seqs` rose from 10 to 25: DIAMOND's cap is per query
  sequence, so an untiled closed genome was previously truncated to 10 subject
  proteins in total.
- **Composition scan FDR integrity.** The secondary |z| gate no longer bypasses
  the Benjamini-Hochberg control (it passed ~1% of windows by chance regardless
  of q-value); it is off by default and, when set, is an additional requirement.
  N-rich (assembly-gap) windows are excluded from the correction pool.
- **The nucleotide bonus is live.** `alienist classify` back-populates
  `nucleotide_taxon`/`nucleotide_relation` into `.foreign_regions.tsv` and
  re-scores the affected rows; the bonus was previously documented and
  grid-searched but could never fire. The file gains a `nucleotide_relation`
  column.
- Assigned-bp counts are inclusive spans (+1 per range); a hit exactly at
  `--expected_ident` now passes assignment; overlap-zone duplicate hits from
  adjacent tiles are collapsed (previously double-counted).

### Added
- `alienist --version`; `build -t/--threads`; `screen` pass-through options
  (`--taxdump`, `--foreign_rank_threshold`, `--expected_ident`,
  `--min_donor_identity`, `--lca_margin`, `--min_ins_del_size`,
  `--region_merge_gap`, `--composition_window/step/fdr`, `--scaled`, `--ksize`,
  `--fast_tile`), making rank-aware foreign calls reachable via `screen`
- `calibrate --calibration_out`; a user calibration overlay
  (`~/.config/alienist/calibration.json` or `$ALIENIST_CALIBRATION`) for
  read-only installs; `region_tsd_bonus` is calibratable
- HTML report shows TSD, codon bias and the nucleotide taxon/relation
- MIT `LICENSE` file; wheels ship `alienist/_calibration.json` (installed
  builds previously fell back silently to uncalibrated defaults); a CI job
  builds and smoke-tests the installed wheel
- CI: Python 3.13, a macOS job (exercises the sequential fallback), sourmash in
  the integration job, and subprocess-aware coverage with honest floors

### Fixed
- Crash paths: KeyError on lineages absent from metadata (empty
  `organism_classification`, taxdump-resolved genera), ZeroDivisionError on
  zero-length alignments and NULL metadata protein lengths, NameError on empty
  UniProt `.dat` input, duplicate SQL columns from mixed-type keys
- Silent failures: sourmash errors now surface stderr and exit non-zero;
  `screen` aborts when the sensitive pass fails and removes stale
  intermediates; `cluster` errors on a missing `--db` instead of silently
  rebuilding the full database; `report` errors on a typo'd basename instead of
  rendering an empty report; `calibrate` exits 1 on an empty benchmark dir
- False failures: a zero-hit DIAMOND run and a database at DIAMOND's implicit
  `.dmnd` path are no longer reported as failures
- Calibration scored a different model than production (missing `tsd` flag,
  wrong nucleotide column name, float-unsafe threshold grids)
- `parse` no longer SHA-256s multi-GB inputs on every run (5 GB cap with a
  recorded skip reason); stalled downloads time out; interrupted
  `uniref_metadata`/`report` writes cannot leave truncated files; per-line
  warning floods are capped; outputs are byte-identical across hash seeds
- `taxonomy.divergence_rank` reports unknown (fail-open) instead of 'same' for
  unclassified taxa; `insertion_confidence` no longer imputes a missing donor
  coverage as 0

## [1.5.0] - 2026-07-16

### Added
- **Codon-usage bias signal.** `.ins.tsv` gains a `codon_bias` column: a synonymous
  codon-usage distance in [0,1] between an identified insertion and the host genome's
  codon usage. Because it compares codon choice *within* each amino-acid family, it
  isolates the horizontal-transfer signal from amino-acid composition (which GC /
  tetranucleotide already capture). Reporting-only (needs `--query`); no calls change.
  New pure `global_functions.codon_counts` / `codon_usage_distance` / `revcomp`. On the
  engineered benchmark the foreign *E. coli* AmpC insert reads 0.72 against a Francisella
  host versus 0.08-0.16 for native inserts.
- **Adaptive tiling (`alienist align --tile auto`).** `--tile` now accepts `auto`, which
  picks a tile size from the query genome: it tiles (50000/5000) only when a contig is
  longer than one tile — exactly when a per-query `--max_target_seqs` cap would drop
  per-gene hits on a long contig — and otherwise aligns whole. `--tile` still accepts an
  explicit integer. The chosen values are recorded in the alignment provenance sidecar.
- **Target-site-duplication (TSD) signal.** `.ins.tsv` gains a `flank_direct_repeat`
  column: the length of the direct repeat (2-12 bp) immediately flanking an identified
  insertion (0 when none). A short direct repeat on both sides of an inserted element is
  a hallmark of transposon / IS-element integration. New pure
  `global_functions.flanking_direct_repeat`, which rejects homopolymer and
  periodic-background pseudo-repeats (a tandem-repeat region does not count as a TSD);
  requires `--query`.
  The foreign-region caller now folds a TSD into its score as a bounded corroboration
  bonus (`region_tsd_bonus`, surfaced in a `tsd` column of `.foreign_regions.tsv`). This
  is strictly non-regressing: a TSD is only computed for insertions already called
  foreign/suspect, so the bonus can only raise the confidence of an already-flagged
  region -- it never removes a call nor flags native DNA. Verified on the engineered
  benchmark (identical high/medium calls and confidences).
- **Tiling feature guard.** `alienist align --tile` now warns that its `--tile_overlap`
  is the largest feature the tiling guarantees to keep intact (a gene or insertion up to
  that length is always fully contained in one tile; anything longer that crosses a tile
  boundary can be split and missed), and flags an overlap below the recommended 5 kb. The
  `--tile_overlap` help text documents the guarantee.
- **Metadata-pipeline and tiling tests.** The previously untested `uniprot_to_sqlite`
  (`.dat` -> SQLite) and its `metadata` wrapper are now covered, including an end-to-end
  check that `parse` consumes the generated `.sql` metadata. A DIAMOND-gated tile-boundary
  test asserts that a hit spanning a tile boundary is recovered and remapped to genome
  coordinates. The integration CI job now enforces a coverage floor (65%).

### Changed
- **Calibration re-validated** against the benchmark regenerated with the current parser
  (588 labelled regions, 73 true foreign). Re-running `alienist calibrate` proposed
  lowering `region_weight_taxonomy` 0.60→0.40, but re-scoring the whole benchmark showed
  identical precision/recall at both call thresholds (no true region demoted); since the
  change is a spurious F1-max tie that would also lower taxonomy-driven cross-family calls
  the benchmark under-represents, it was not adopted. All committed parameters are
  re-confirmed; the `_calibration.json` provenance records the re-validation. Insertion
  thresholds stay at defaults (only one labelled true insertion). See
  `docs/2026-07-15-recalibration.md`.

- **The compositional anomaly scan now runs by default** (when `--query` is given), rather
  than only with `--composition_scan`; disable it with `--no_composition_scan`. It detects
  non-coding foreign DNA the protein search misses -- genomic islands, prophage,
  intergenic inserts. On the regenerated benchmark this is decisive: three of the five
  cases (a CRISPR/Cas9 knock-in and the *E. coli* MG1655 / *Salmonella* LT2 genomic
  islands) have **no** confident foreign region without it. Verified non-regressing across
  all five cases -- every high/medium region called with the scan off is still covered by
  a high/medium region with it on (composition merges and raises, it never drops a call);
  compositional-only anomalies remain low-confidence unless corroborated. `screen` runs
  the scan in its final parse for the same reason (`alienist/screen.py`). The old
  `--composition_scan` flag is accepted but redundant.

- **Robustness hardening.** `parse` no longer aborts when some alignment subject IDs are
  absent from the metadata (those hits are skipped with a warning; only a total mismatch
  is fatal), and the SQLite metadata loader skips rows with a missing/malformed
  taxonomy_id or organism_classification instead of crashing. On macOS, `--threads > 1`
  now falls back to sequential processing with a clear warning rather than using an
  unsafe fork. `align`, `build` and `cluster` report a clear error when the `diamond`
  binary is missing (instead of a bare traceback), and `align` validates the query FASTA
  (empty / headerless is fatal; a protein query warns that blastx expects nucleotide).
  A multiprocessing-worker invariant violation now raises cleanly instead of calling
  `sys.exit` inside the child.

## [1.4.0] - 2026-07-14

### Added
- **Whole-contig foreign detection.** parse now computes the genome-level dominant
  family (most assigned bp across all contigs) and flags any contig whose confidently
  assigned dominant family differs from it as a foreign region (`foreign_contig`
  evidence type). This surfaces a foreign plasmid, prophage or contaminant assembled as
  its own contig, which the per-contig organism-conflict path and the composition scan
  both miss (no intra-contig competitor, near-uniform composition). Low-confidence
  (nearest-relative) contigs are not flagged.
- **Forensic provenance.** `run_info.json` now records input SHA-256 checksums
  (alignment / metadata / query), a UTC timestamp, the execution environment (Python,
  platform, git commit), the actual execution mode (sequential / fork), the full
  parameter set, and the effective scoring parameters (`STAT_PARAMS`) that decided every
  call. `alienist align` writes a `<output>.align_info.json` sidecar (DIAMOND version,
  full command, input checksums) which parse ingests, so the manifest reproduces the
  alignment step. `alienist calibrate` stamps a `_provenance` block into
  `_calibration.json` (and the shipped file documents its origin); `alienist download`
  writes a per-file provenance sidecar (URL, UTC time, size, SHA-256). The HTML report
  footer surfaces this provenance (inputs + checksums, DIAMOND version, environment).
  New `alienist/provenance.py` module.

### Fixed
- **Insertion/deletion coordinate correctness.** Insertion query coordinates are now
  derived from the query bases actually consumed rather than the alignment-column index,
  so an upstream query gap within the same HSP no longer shifts the reported locus or
  the GC/tetranucleotide extraction window. Deletion coordinates in `.calls.tsv` are
  reported in reference amino-acid units instead of a mixed amino-acid/nucleotide scale,
  and the insertion size (previously always ~1) now reflects the inserted span.
- **Guarded DIAMOND parsing.** A malformed alignment file (a default 12-column
  outfmt-6, a truncated final line, a stray header) now produces a clear "expected 15
  tab-separated columns ... got N on line L" message and a non-zero exit instead of an
  opaque traceback.
- **`--taxdump` no longer fails closed.** A donor or host taxid absent from the taxdump
  falls back to the positional family comparison rather than being labelled native, so
  supplying a taxdump can no longer reduce sensitivity.
- **Composition scan ignores assembly gaps.** N-rich windows (GC 0.0) are excluded from
  the anomaly background and are never flagged (`reason=too_many_n`), removing spurious
  "foreign" candidates over scaffold gaps.
- `alienist align` reports a clear error when the `diamond` binary is missing instead of
  raising a bare `FileNotFoundError`.

### Changed
- The HTML report now makes the detection **hierarchy** explicit, so a "none" in one
  section no longer reads as a contradiction of another. The "Foreign regions" table is
  framed as the primary result and carries an evidence-type key (insertion / conflict /
  composition / unassigned / mobility) mapping each region's evidence to the section that
  details it. The component sections are grouped under an "Evidence detail" divider that
  states a source reporting nothing is normal, are tagged by evidence type
  ("protein-coding", "split assignment"), and their empty states reassure and
  cross-reference the primary result instead of a bare "none detected".
- The compositional anomaly-scan chart now lays multiple contigs end-to-end
  (Manhattan-style) with alternating shaded bands and per-contig x-axis labels, so a
  point's contig is identifiable — previously all contigs shared one position axis and
  overlapped, leaving only the hover text to disambiguate.
- The HTML report now leads with the unified foreign-region calls (the primary detection
  output) instead of the protein-insertion count. Previously a run whose foreign DNA was
  non-coding (a genomic island, a CRISPR/Cas9 knock-in reported as a cross-family
  conflict) headlined "0 foreign insertions" even though foreign regions were called; the
  hero and a new "Foreign regions called (N / total)" stat card now surface those calls,
  the foreign-regions table moves above the charts, and its caption states how many
  high/medium calls are shown and how many low-confidence candidates are omitted. Falls
  back to the insertion count for older outputs / `--no_foreign_regions`.

## [1.3.1] - 2026-07-12

### Changed
- README now leads with the unified foreign-region caller as the primary detection
  output: broadened the overview to foreign DNA (insertions, contamination, genomic
  islands), pointed the quick start at `<basename>.foreign_regions.tsv`, and documented
  the region-caller flags (`--no_foreign_regions`, `--region_merge_gap`,
  `--min_donor_identity`) and the shipped calibration. Documentation only.

## [1.3.0] - 2026-07-12

### Added
- `alienist calibrate` now tunes the **foreign-region caller** (weights, call thresholds
  and the composition-only cap), not just insertion confidence. Because
  `.foreign_regions.tsv` carries every input signal, candidate parameters are re-scored via
  `regions.score_region` from the persisted benchmark outputs. A reproducible benchmark
  recipe (`tests/eval/build_region_benchmark.py`) assembles scenario-spanning cases:
  IslandPick reference genomic islands (Salmonella LT2, E. coli MG1655, O157:H7 Sakai), the
  engineered *Francisella* example, and a CRISPR/Cas9 knock-in.
- A data-backed `alienist/_calibration.json` from that benchmark. See
  `docs/2026-07-12-region-calibration.md`.

### Changed
- Calibrated `region_composition_only_cap` 0.55 → **0.30**: a compositional anomaly with no
  taxonomic/protein corroboration is now a *low* candidate rather than a *medium* foreign
  call. On the benchmark this cut region false positives from 245 to 5 (precision
  0.14 → 0.62); taxonomy/protein-corroborated calls (engineered insertions, CRISPR Cas9,
  cross-family islands) are unaffected. Such regions are still surfaced (in
  `.foreign_regions.tsv` / `.composition.tsv` and to the nucleotide layer), just not
  asserted as confident foreign without corroboration.

### Fixed
- `calibrate` no longer writes degenerate thresholds from insufficient data (a single
  labelled insertion previously collapsed the max-F1 threshold to 0.0); a minimum labelled
  count with both classes is now required before a parameter is moved off its default.

## [1.2.0] - 2026-07-12

### Added
- Unified foreign-region caller: `parse` writes `<basename>.foreign_regions.tsv`, one
  ranked list of foreign regions that fuses intra-gene insertions, organism-conflict
  subranges, compositional anomalies, protein-free (`unassigned`) regions and mobility
  genes into a single `confidence`/`call` per region. This detects foreign DNA that does
  not interrupt a single gene — intergenic non-coding inserts, multi-gene genomic
  islands, prophage and contig-edge elements — which the per-insertion output alone
  misses. New pure module `alienist/regions.py`; `region_*` weights in `STAT_PARAMS`
  (calibratable). Controlled by `--no_foreign_regions` and `--region_merge_gap`; the
  report gains a "Foreign regions" section and `evaluate` a `foreign_region_metrics`.
- `parse --min_donor_identity`: admits secondary (non-host) organisms at a lower identity
  than `--expected_ident` during the per-contig assignment, so a foreign block from a
  species absent in the reference database (matched only to a distant relative) still
  wins its range and is reported as a foreign region.
- In-process unit tests for the `parse` classification engine
  (`tests/test_parse_engine.py`), covering organism assignment (`get_winner`),
  foreign-insertion detection, and the error return codes.
- A test-coverage floor in continuous integration (`pytest-cov`,
  `--cov-fail-under=55`); `parse.py` coverage rose from 0% to about 72% and the
  package total from 39% to about 59%.

### Changed
- The foreign-region taxonomy signal is damped by the host contig's assignment
  confidence, so a family mismatch on a low-confidence (nearest-relative) host is not
  over-called. An anomalous composition window with no protein hit is labelled
  `unassigned` rather than `composition`, making the protein-path blind spot explicit.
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

[Unreleased]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.13.0...HEAD
[1.13.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.12.0...v1.13.0
[1.12.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.11.0...v1.12.0
[1.11.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.10.1...v1.11.0
[1.10.1]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.10.0...v1.10.1
[1.10.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.9.0...v1.10.0
[1.9.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.8.0...v1.9.0
[1.8.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.7.3...v1.8.0
[1.7.3]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.7.2...v1.7.3
[1.7.2]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.7.1...v1.7.2
[1.7.1]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.7.0...v1.7.1
[1.7.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.6.0...v1.7.0
[1.6.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.5.0...v1.6.0
[1.5.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.4.0...v1.5.0
[1.4.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.3.1...v1.4.0
[1.3.1]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.3.0...v1.3.1
[1.3.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.2.0...v1.3.0
[1.2.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/FOI-Bioinformatics/alienist/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/FOI-Bioinformatics/alienist/releases/tag/v1.0.0
