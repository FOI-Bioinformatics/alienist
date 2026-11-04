# Input formats Alienist reads

Reference for the external formats the pipeline consumes: the DIAMOND alignment,
UniProt `.dat` records, and the generic TSV metadata.

## DIAMOND alignment (outfmt 6, 15 columns)

`alienist align` requests exactly these columns, and `parse` requires all 15:

```
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped
```

The list is also the `DIAMOND_COLUMNS` constant in `alienist/parse.py`, which is
what the format check validates against — a file produced with DIAMOND's default
outfmt 6 (12 columns, no gapped sequences) is rejected with a diagnostic, because
the gapped query and subject sequences are what insertion detection reads.

`parse` also rejects a file that appears truncated, for example by an interrupted
DIAMOND run: a row whose gapped query and subject sequences differ in length, a
final line with no newline (DIAMOND always writes one, so a hand-edited file needs
one too), or a truncated gzip stream. A file cut exactly at a row boundary cannot be
told apart from a complete one. A file with no rows produces a warning, not an error,
because a search can legitimately find nothing. The row order of the file does not
affect any output: contigs are processed and written in name order.

Equivalent command:

```
diamond blastx \
    --db uniprot_sprot.dmnd \
    --query genome.fasta \
    --max-target-seqs 0 \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend \
               sstart send evalue bitscore qstrand qseq_gapped sseq_gapped \
    --out alignment.blast
```

`--max-target-seqs 0` (exhaustive) matters: the cap is applied **per query
sequence**, so on a whole contig it is per contig rather than per gene. See
`docs/2026-08-17-recalibration.md` for a case where a cap of 25 removed the true
donor from the alignment entirely. `screen`'s fast pass tiles the assembly and, by
default, keeps 4 targets per kb of tile for the same reason (a flat 25 per 50 kb
tile let a large protein family crowd the host out of a contig; see
`docs/2026-11-01-pipeline-audit.md`, H1).

The file may be gzipped: every reader decides by the `.gz` suffix, and `align -o
<name>.gz` writes gzip. The provenance sidecar `<alignment>.align_info.json` also
matches a gzipped copy of the alignment it describes.

## UniProt `.dat` records

`alienist metadata` reads the UniProt flat-file format. One entry per record,
line codes in the first two columns:

| Code | Content | Occurrence |
| --- | --- | --- |
| `ID` | Identification | Once; starts the entry |
| `AC` | Accession number(s) | Once or more |
| `DT` | Date | Three times |
| `DE` | Description | Once or more |
| `GN` | Gene name(s) | Optional |
| `OS` | Organism species | Once or more |
| `OG` | Organelle | Optional |
| `OC` | Organism classification | Once or more |
| `OX` | Taxonomy cross-reference | Once |
| `OH` | Organism host | Optional |
| `RN` | Reference number | Once or more |
| `RP` | Reference position | Once or more |
| `RC` | Reference comment(s) | Optional |
| `RX` | Reference cross-reference(s) | Optional |
| `RG` | Reference group | Once or more (optional if `RA`) |
| `RA` | Reference authors | Once or more (optional if `RG`) |
| `RT` | Reference title | Optional |
| `RL` | Reference location | Once or more |
| `CC` | Comments or notes | Optional |
| `DR` | Database cross-references | Optional |
| `PE` | Protein existence | Once |
| `KW` | Keywords | Optional |
| `FT` | Feature table data | Once or more in Swiss-Prot, optional in TrEMBL |
| `SQ` | Sequence header | Once |
| (blanks) | Sequence data | Once or more |
| `//` | Termination line | Once; ends the entry |

Alienist uses `OC` (lineage), `OX` (taxonomy id), `OS` (organism), the sequence
length from `SQ`, and `DE` (description, for the mobility-element signal).

## TSV metadata (`--metadata_format tsv`)

A tab-separated table with a header row, for custom databases and for UniRef
(`alienist uniref_metadata` writes it). Detected from a `.tsv` or `.txt` name,
gzipped or not; one row per subject ID as the alignment names it (the part after
the last `|`, unless `--do_not_split_id`).

| Column | Required | Content |
| --- | --- | --- |
| `id` | yes | Subject ID |
| `taxonomy_id` | yes | NCBI taxonomy ID (integer) |
| `organism` | yes | Organism name |
| `organism_classification` | yes | Lineage, root to genus, `;`-separated, in the UniProt `OC` convention (no species); may be empty when unknown |
| `sequence_length` | yes | Protein length in residues (integer) |
| `protein_name` or `description` | no | Protein name, for the mobility-element signal |
| `family`, `genus` | no | Names resolved by true rank; an empty value means unresolved at that rank |

Without `family`/`genus`, `parse` reads them positionally from the lineage's last
two entries (family, genus), which is why the lineage must end at the genus. With
the columns present, they win, and an empty value becomes the `no_fam`/`no_genus`
placeholder; a placeholder is compared through the lineages, so a cluster resolved
only above family is foreign when its lineage diverges from the host's and not when
it is an ancestor of it. `uniref_metadata` writes both columns, resolved from an
NCBI taxdump; without a taxdump it leaves the lineage and both columns empty, so
nothing is called foreign by family.

Rows with a non-integer `taxonomy_id` or `sequence_length`, or too few fields, are
skipped and counted rather than aborting the load. A metadata file that names the
subjects of a second database (a UniRef fast database next to UniProt metadata) is
passed to `parse` with `--extra_metadata`, or to `screen` with `--fast_metadata`.
