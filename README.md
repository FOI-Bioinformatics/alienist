# ProPol

Initial push of ProPol: A software to determine organism(s) of an assembly and to detect foreign sequences. Draft script, to be updated.

# Installation
## Initiate environment, clone repository, and install
```
mamba create -n propol diamond biopython

# Clone the repo (or download the ZIP and unpack it manually)
git clone https://github.com/FOI-Bioinformatics/propol
pip install propol/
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
propol build --input uniprot_sprot.fasta.gz --output swissprot.dmnd

# build metadata database (optional, if the software is used more than once then converting the .dat.gz file to .sql results in faster runtime)
propol metadata --input uniprot_sprot.dat.gz --output swissprot.sql
```

Align query to sequence database:
```
propol align --database swissprot.dmnd --query query.fasta --output query_out.blast
```

Parse alignment output, determine organism(s) and detect foreign sequences using the metadata database:
```
propol parse --database swissprot.sql --input query_out.blast --output propol_out --basename query
```

# Output
Description of output files:

| header | header |
| ------ | ------ |
| \<basename\>.calls_overview.tsv | Overview of calls |
| \<basename\>.calls.tsv | Short SNP/INS/DEL, to be implemented |
| \<basename\>.ins.tsv | Insertions with identified sequence |
| \<basename\>.query.tsv | Detailed description of organism assignments to contigs | 
| \<basename\>.query_conflicts.tsv | Identified organism conflicts (hits to multiple organisms) |


## Example dataset conclusion:
* The AMPC "AMPC_ECOLI" antibiotic resistance gene, size ~1 kbp inserted into gene "SECA_FRATN" at contig and posistion `NZ_JACVMB010000018.1 @ 16128` is found in file `propol_out/query.ins.tsv` (shown in image below)
  ![image](example_data/query.ins.png)

* The two B. Thuringiensis genes, CryA and CryB, size ~7.2 kbp, at contig and position `NZ_JACVMB010000019.1 @ 46369-53631` is found in files `propol_out/query.query.tsv` (shown in image below) and `propol_out/query.query_conflicts.tsv`
  ![image](example_data/query.query.png)
