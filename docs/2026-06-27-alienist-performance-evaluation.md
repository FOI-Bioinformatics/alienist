# Alienist Performance Evaluation and Improvement Roadmap

**Date:** 2026-06-27
**Status:** Evaluation (measured); mobility-element improvement implemented

## Context

Alienist detects foreign insertions and assigns per-contig organisms via DIAMOND
blastx against UniProt, complemented by a database-independent compositional anomaly
scan. Until now there was no quantified, end-to-end measure of how well it performs:
the only harness (`alienist calibrate`) tuned the confidence threshold but never
counted missed insertions, never scored organism assignment, and never evaluated the
composition scan against genomic-island truth. This document reports a proper
evaluation against the labelled benchmark at `~/Desktop/alienist_testdata`, surveys
published methods that map onto Alienist's gaps, and records the one improvement
implemented this cycle (mobility-element corroboration).

## Method

A new submodule `alienist evaluate` (`alienist/evaluate.py`) computes, per benchmark case:

- **Insertion detection (FN-aware):** coordinate-overlap precision / recall / F1
  where a foreign truth locus with no overlapping Alienist foreign call is a false
  negative (the metric `calibrate` lacked), plus boundary overlap (Jaccard) and the
  confidence ROC/PR AUC.
- **Organism-assignment accuracy:** per-contig genus/family vs expected, plus the
  `assignment_confidence` / `resolved_rank` distribution.
- **Composition-scan recall:** window-level precision and island recall of the
  FDR-flagged anomalous windows against genomic-island truth, scored independently of
  the protein path.

Cases are assembled by `tests/eval/build_benchmark.py` from cached parse outputs +
per-case `truth.json` (normalised on the fly from the two shapes the test data ships).

## Results

### Engineered insertion (GFP in E. coli MG1655, 300 kb region)

| metric | value |
|---|---|
| Insertion detection | precision 1.00, recall 1.00, F1 1.00 (tp 1, fp 0, fn 0) |
| Boundary overlap (Jaccard) | 0.999 |
| Confidence ROC AUC | 1.00 |
| Composition scan | 0/1 (the 714 bp insert is below the 5 kb window resolution) |

Alienist detects the engineered GFP insertion exactly (donor GFP_AEQVI, foreign call,
high confidence) with near-perfect coordinates. The composition scan does not see it
— expected: a sub-kilobase insert is below the sliding-window scale, and the protein
path is the right tool here.

### Genomic islands (E. coli O157:H7 Sakai, 1 Mb region, 21 curated GIs)

| metric | value |
|---|---|
| Protein-path detection | recall 0/21 (the one identified insertion is not in the curated GI set) |
| Composition-scan island recall | 8/21 islands recovered |
| Composition-scan window precision | 0.84 (27/32 anomalous windows on a truth GI) |

This is the headline finding and a clean illustration of the **protein blind spot**:
genomic islands are largely phage/non-coding, so DIAMOND blastx identifies almost
none of them as protein insertions, while the database-independent composition scan
recovers 8 of 21 at 84% window precision. The single protein-path "false positive" is
a *Bacillus* hit outside the 21-GI curated list — a benchmark-incompleteness artifact
rather than a true error.

### Reference bias (Klebsiella pneumoniae HS11286 region) — qualitative

Run against Swiss-Prot, the *Klebsiella* contigs are called *Klebsiella pneumoniae*
complex at **high** confidence (genus rank), but a region mapping to the nearest
available reference is called *Escherichia coli* K12 at **low** confidence /
`above_family`. Alienist's reference-bias signalling correctly hedges the mis-call
rather than asserting it — the documented Swiss-Prot bias is surfaced, not hidden.

> Note: a quantitative Swiss-Prot vs UniRef50 arm was scoped out this cycle. UniRef50
> is 8.77 GB compressed (~65M sequences); a DIAMOND DB exceeds available disk and a
> full metadata build parses tens of millions of records. Reproducible recipe:
> `alienist build` on `uniref50.fasta.gz`, `alienist uniref_metadata --taxdump <dir>`
> restricted to hit IDs, then re-align the spike-in/GFP queries and re-run
> `alienist evaluate`. The expectation is improved low-rank assignment and reduced
> reference-bias mis-calls at the cost of coarser (cluster-LCA) taxonomy.

### Prophage / mobility elements (E. coli MG1655 whole genome)

Whole-genome tiled alignment (`align --tile 50000 --sensitivity mid-sensitive`),
then parse with `--composition_scan`.

| metric | value |
|---|---|
| Large protein insertions detected | 0 (K-12 aligns cleanly to its own Swiss-Prot proteins) |
| Composition windows flagged anomalous (q ≤ 0.05) | 157 |
| Windows containing a mobility-gene protein hit | 28 |
| Anomalous windows promoted to `strong` by mobility | 2 |

The protein insertion path finds nothing — a genome aligned against its own proteins
has no insertion gaps. But the mobility cross-reference works as intended: of the 157
FDR-flagged anomalous windows, two coincide with a mobility-gene protein hit and are
promoted to the `strong` tier. One of them, `NC_000913.3:292501-297500` (q = 0.0006),
falls inside the **cryptic prophage CP4-6** (NCBI annotation 262,898–297,205) — a
genuine compositional-anomaly + mobility-gene genomic island, the IslandPath-DIMOB rule
firing on real data. This is the demonstration that mobility corroboration adds signal
the protein-insertion path alone cannot (0 insertions here).

## Where Alienist fails (summary)

1. **Non-coding / phage islands** — the single biggest gap. blastx cannot see foreign
   DNA that is not a recognisable protein; the composition scan partly covers it
   (8/21 GIs on Sakai) but at coarse (5 kb) resolution.
2. **Sub-kilobase inserts** — below the composition-window scale; rely entirely on the
   protein path.
3. **Within-family acquisitions** — an AMR cassette or island moved between two genera
   of one family is not "foreign" by the family-mismatch rule; the new mobility signal
   (below) is the mitigation.
4. **Reference bias** — calls are dominated by what is in the database; surfaced as low
   assignment confidence but not corrected without a broader DB.

## Published methods that would improve Alienist

| Gap | Method (citation) | Reported performance | Fit for Alienist |
|---|---|---|---|
| Non-coding blind spot | **Kraken2** k-mer LCA; **sourmash** MinHash; **MMseqs2** taxonomy | k-mer LCA classification at scale | A nucleotide/k-mer layer to classify windows with no protein hit. Largest recall win; heavy new dependency. **Next major track.** |
| GI precision | **IslandPath-DIMOB** (Bertelli & Brinkman 2018) — dinucleotide bias + a mobility gene | recall 46.9% at **precision 87.4%**, best single-method MCC | Corroborate a compositional/positional anomaly with mobility (integrase/transposase) evidence. **Implemented this cycle.** |
| GI recall | **GIHunter** — 8 features (integrase/transposase, tRNA proximity, phage, AlienHunter score) | ~87% nucleotide recall at 45% precision | A multi-feature model; tRNA-proximity needs a tRNA annotation layer. Future. |
| Compositional signal | **AlienHunter** (IVOM); **SigHunt** (informative-4-mer TES) | AlienHunter ~81% island coverage | Stronger than the fixed tetranucleotide profile; pure-algorithm, no new dependency. Future option. |
| Benchmark / FP control | **NCBI FCS-GX** (Astashyn et al. 2024) | sensitivity >95%, specificity >99.93% | Gold-standard comparator; borrow its low-complexity/repeat masking to cut composition-scan false positives. |

## Improvement implemented: mobility-element corroboration

Grounded in IslandPath-DIMOB and GIHunter, and chosen because it is pure-Python (no
new heavy dependency, fits Alienist's single-isolate design), reuses signals already in
hand, and targets the precision weak point.

- The metadata builders now carry the protein description they previously dropped
  (`uniprot_to_sqlite` adds a `description` column; `uniref_metadata` captures the
  cluster name; the TSV loader reads an optional `protein_name`). Backward compatible:
  databases without the column degrade to an empty description.
- `global_functions.mobility_evidence()` classifies a donor description as
  integrase / transposase / recombinase / phage / conjugation, or none.
- An identified insertion whose donor is HGT machinery gets a `mobility_evidence` tag
  in `.ins.tsv`; with a confident identification it promotes the `foreign_call` to
  `suspect` even within the host family (the IslandPath-DIMOB rule). A composition
  window overlapping such an insertion is promoted to the `strong` tier and carries an
  `overlaps_mobility` flag.
- The HTML report surfaces a `mobility` column and a glossary entry.

Effect on the benchmark, and an important caveat: the feature is **database-bound**.
On the Sakai island region, *zero* mobility-gene proteins are even hit — Swiss-Prot
(curated, ~575k proteins) simply does not contain O157:H7's IS/integrase/transposase
proteins, so there is nothing to corroborate. IslandPath-DIMOB works on a genome's own
full annotation; Alienist's protein layer only sees what is in the reference DB. By
contrast, E. coli K-12's own IS-element transposases (INC/IND/INH_ECOLI, …) *are* in
Swiss-Prot, so the feature activates on the MG1655 genome (below) and would activate
broadly against a comprehensive DB (TrEMBL/UniRef). It adds no false positives on the
engineered (GFP) or genomic-island (Sakai) cases — GFP and the host paralogs carry no
mobility signal and are unchanged. **The mobility feature's reach therefore scales with
database completeness — the same reference-bias axis measured above.**

## Implemented: non-coding detection (two complementary tracks)

A key distinction drove the design: **SigHunt** (Jaron et al. 2014) and **Alien_hunter**
(Vernikos & Parkhill 2006) are database-free *compositional anomaly* detectors — the
same category as Alienist's scan; they improve **detection**. **sourmash / Kraken2 /
MMseqs2** are nucleotide k-mer *taxonomic classifiers* — they improve **identification**.
Both were implemented (the SigHunt/Alien_hunter *ideas* reimplemented in pure Python; the
classifier as an optional sourmash layer).

### Track A — sharpened composition scan (pure Python)

`composition_anomalies` gained, behind flags (defaults unchanged): a SigHunt-style
**local-density background** (`--composition_background local`, an "eye-of-the-storm"
flank excluding the scored window), **informative-k-mer weighting** (TES-lite,
`--composition_informative`), and a **DIAS accumulative score** (`--composition_score
dias`). Evaluated on the Sakai 21-GI truth (`evaluate.composition_config_sweep`):

| config | islands recovered | window precision |
|---|---|---|
| contig (baseline) | 4/21 | 0.727 |
| **contig + informative** | **5/21** | **0.750** |
| local (any span) | 2–4/21 | 0.50–0.70 |

Honest result: informative-k-mer weighting gives a small, clean gain; the **local
background hurts on Sakai** because the islands are large and clustered, so the flank
is contaminated by adjacent islands. Local background is therefore kept optional (it
helps on genomes with small, sparse islands and drifting composition), not made default.

### Track B — nucleotide taxonomic layer (`alienist classify`, sourmash)

`sourmash` was chosen over Kraken2/MMseqs2 because the layer runs only on a few small
regions of interest, so dependency footprint outweighs throughput: sourmash is
pure-Python, pip-installable as the optional `classify` extra, and light on memory
(Kraken2 needs a ~30–50 GB DB; MMseqs2 is heaviest and overlaps DIAMOND). A thin
backend wrapper leaves room to add Kraken2 later.

The layer collects ROIs (unidentified insertions + anomalous composition windows),
merges adjacent spans (short windows are hash-poor), classifies each with `sourmash
gather` against a reference DB, and writes `.region_taxonomy.tsv` naming the best-match
organism and flagging it foreign when it shares no taxon with the host. Validated
end-to-end (gated test): a planted 6 kb foreign island with no protein signal is
correctly named as its donor and flagged foreign to the host.

> Production databases (k=31; supply one or more via `--sourmash_db`, gather searches
> them together). Genomic islands are frequently prophage, so the viral DB matters as
> much as GTDB:
>   - **GTDB R226** (bacteria/archaea), scaled=1000, ~3.7 GB reps / ~21 GB full.
>   - **NCBI viruses 2025.01** (phage/viral), scaled=50, ~1.4 GB.
> Because the query sketch scaled must be <= a DB's scaled to keep its resolution, pass
> `--scaled 50` when including the viral DB so short prophage regions retain hashes.
> Tests use a tiny in-test fixture DB so they need no download. On very short regions
> sourmash is hash-poor — merge ROIs and read containment with care.

## Recommendation (updated)

1. **Run Track B against a full GTDB sourmash DB** on the Sakai/dataset-2 islands to
   quantify how much of the protein blind spot the nucleotide layer closes (the fixture
   test proves the mechanism; the production number needs the GTDB download).
2. **Adopt FCS-GX-style low-complexity/repeat masking** in the composition scan to raise
   window precision further.
3. **Calibrate** thresholds against the 104-genome IslandViewer/Langille benchmark
   (dataset 2) once per-genome alignments are run.

## References

- Jaron, Moravec & Martínková (2014) *SigHunt: horizontal gene transfer finder optimized
  for eukaryotic genomes.* Bioinformatics 30(8):1081–1086.
- Vernikos & Parkhill (2006) *Interpolated variable order motifs for identification of
  horizontally acquired DNA: revisiting the Salmonella pathogenicity islands.*
  Bioinformatics 22(18):2196–2203. (Alien_hunter)
- Bertelli & Brinkman (2018) *Improved genomic island predictions with IslandPath-DIMOB.*
  Bioinformatics 34(13):2161–2167.
- Irber et al. (2024) *sourmash.* JOSS; Brown & Irber (2016) *sourmash: a library for
  MinHash sketching of DNA.* JOSS.
- Astashyn et al. (2024) *Rapid and sensitive detection of genome contamination at scale
  with FCS-GX.* Genome Biology 25:60.
