# Alienist

Initial push of Alienist: A software to determine organism(s) of an assembly and to detect foreign sequences. Draft script, to be updated.

# Installation
## Initiate environment, clone repository, and install
```
mamba create -n alienist diamond biopython

# Clone the repo (or download the ZIP and unpack it manually)
git clone https://github.com/FOI-Bioinformatics/alienist
pip install alienist/
```

# Example data
Find the example dataset in `example_data/` named `query.fasta`. It is a Francisella genome (Novicida subspecies, strain FSC595) with two insertions:
1. An AMPC antibiotic resistance gene ("AMPC_ECOLI"; Escherichia coli K12 Beta-lactamase), size ~1 kbp inserted into a gene ("SECA_FRATN"; Francisella subsp. Novicida Protein translocase subunit SecA) at contig and posistion `NZ_JACVMB010000018.1 @ 16128`
2. Two B. Thuringiensis genes, CryA and CryB, size ~7.2 kbp, "recombined" (INDEL) at contig and position `NZ_JACVMB010000019.1 @ 46369-53631`

# Usage
Download Swiss-Prot version of uniprot sequence and metadata files (fasta and text files at https://www.uniprot.org/help/downloads):
```
# download sequence file
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz

# download metadata file
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz
```

Build databases for sequence and metadata:
```
# build diamond sequence database
alienist build --input uniprot_sprot.fasta.gz --output swissprot.dmnd

# build metadata database (optional, if the software is used more than once then converting the .dat.gz file to .sql results in faster runtime)
alienist metadata --input uniprot_sprot.dat.gz --output swissprot.sql
```

Align query to sequence database:
```
alienist align --database swissprot.dmnd --query query.fasta --output query_out.blast
```

By default `align` runs an exhaustive search (`--max_target_seqs 0`), which is
correct but slow for whole genomes because DIAMOND applies the hit cap per query
sequence (per contig, not per gene). For a faster whole-genome run use `--tile`,
which splits each contig into overlapping windows so the cap applies per region,
then remaps hits back to genome coordinates:
```
alienist align --database swissprot.dmnd --query genome.fasta --output genome.blast --tile 50000
```
Note: with very small tile blocks DIAMOND can deadlock when using all CPU cores;
if `align --tile` stalls, pass a lower `--threads` (e.g. `--threads 4`).

Parse alignment output, determine organism(s) and detect foreign sequences using the metadata database:
```
alienist parse --database swissprot.sql --input query_out.blast --output alienist_out --basename query
```

Optional analyses:
* `--taxdump <dir>` (an NCBI taxdump directory with `nodes.dmp`/`names.dmp`)
  resolves family/genus by true taxonomic rank and grades each foreign call by how
  far the donor and host diverge (`divergence_rank`, `foreign_call` =
  foreign/suspect/native). Without it, family/genus fall back to the positional
  last-two lineage entries.
* `--composition_scan` (requires `--query`) writes a sliding-window
  GC/tetranucleotide anomaly scan (`<basename>.composition.tsv`) that flags
  compositionally atypical regions independent of protein hits, complementing the
  protein-family foreign detection.

# Output
Description of output files:

| header | header |
| ------ | ------ |
| \<basename\>.calls_overview.tsv | Overview of calls |
| \<basename\>.calls.tsv | Short SNP/INS/DEL, to be implemented |
| \<basename\>.ins.tsv | Insertions with identified sequence (incl. `divergence_rank` and a graded `foreign_call`) |
| \<basename\>.query.tsv | Per-contig organism assignments (incl. `resolved_rank` and `assignment_confidence`) |
| \<basename\>.query_conflicts.tsv | Identified organism conflicts (hits to multiple organisms) |
| \<basename\>.composition.tsv | Compositional anomaly scan (only with `--composition_scan`) |


## Example dataset conclusion:
* The AMPC "AMPC_ECOLI" antibiotic resistance gene, size ~1 kbp inserted into gene "SECA_FRATN" at contig and posistion `NZ_JACVMB010000018.1 @ 16128` is found in file `alienist_out/query.ins.tsv` (shown in image below)
  ![image](example_data/query.ins.png)

* The two B. Thuringiensis genes, CryA and CryB, size ~7.2 kbp, at contig and position `NZ_JACVMB010000019.1 @ 46369-53631` is found in files `alienist_out/query.query.tsv` (shown in image below) and `alienist_out/query.query_conflicts.tsv`
  ![image](example_data/query.query.png)
