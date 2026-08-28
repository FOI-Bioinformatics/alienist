# Input formats Alienist reads

Reference for the two external formats the pipeline consumes. Previously these
notes sat inside `alienist/parse.py` as bare string literals — expressions
evaluated and discarded at import, one of them 29 lines long and wedged inside
`main()` between two unrelated steps.

## DIAMOND alignment (outfmt 6, 15 columns)

`alienist align` requests exactly these columns, and `parse` requires all 15:

```
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped
```

The list is also the `DIAMOND_COLUMNS` constant in `alienist/parse.py`, which is
what the format check validates against — a file produced with DIAMOND's default
outfmt 6 (12 columns, no gapped sequences) is rejected with a diagnostic, because
the gapped query and subject sequences are what insertion detection reads.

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
donor from the alignment entirely.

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
