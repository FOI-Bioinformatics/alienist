# ProPol

Initial push of ProPol: A (to be) suite of scripts to determine organism(s) of genome assemblies and to detect foreign sequences. Draft script published here, to be updated.

To be implemented:
- Implement SQL database of diamond_datafile for speedup
- Further organize and format output
- Wrapper for complete workflow

# Installation
## Initiate environment, clone repository, and install
conda create -n propol diamond biopython

git clone <repo>
pip install propol/

## Download sequence and metadata
Head to UniProt.org, select swissprot (curated) or uniprot (full) database
```
https://www.uniprot.org/help/downloads
```

```
# Make directory for files
mkdir uniprot && cd uniprot

# Get sequence
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz

# Get metadata
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz
```

# Example data
Please find example dataset in example_data/ named `query.fasta`. It is a Francisella genome with two insertions:
1. An AMPC antibiotic resistance gene, size ~1 kbp inserted at contig and posistion `NZ_JACVMB010000018.1 @ 16128`
2. Two B. Thuringiensis genes, CryA and CryB, size ~7.2 kbp, "recombined" (INDEL) at contig and position `NZ_JACVMB010000019.1 @ 46369-53631`

# Usage
## Make diamond database
```
diamond makedb --in uniprot_sprot.fasta.gz --db uniprot_sprot.dmnd
```

## Run Diamond
```
cd ..
diamond blastx \
--db uniprot/uniprot_sprot.dmnd \
--threads 16 \
--query query.fasta \
--out diamond.out \
--max-target-seqs 999999999 \
--outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped
```

## Run ProPol
```
propol_run \
--input diamond.out \
--swissprot uniprot/uniprot_sprot.dat.gz \
--output propol_out \
--basename query
```

## Output description

| header | header |
| ------ | ------ |
| \<basename\>.calls_overview.tsv | Overview of calls |
| \<basename\>.calls.tsv | Short SNP/INS/DEL, to be implemented |
| \<basename\>.ins.tsv | Insertions with identified sequence |
| \<basename\>.query.tsv | Detailed description of assignments to contigs | 
| \<basename\>.query_conflicts.tsv | Identified assigment conflicts (hits to multiple organisms) |
