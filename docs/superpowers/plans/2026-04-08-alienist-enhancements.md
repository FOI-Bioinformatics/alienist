# Alienist Enhancements Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add generic TSV metadata support, tunable max-target-seqs, and GC content analysis for detected insertions.

**Architecture:** Three independent features touching `align.py`, `parse.py`, and `global_functions.py`. Feature 1 (TSV loader) adds a new metadata loading branch. Feature 2 (max-target-seqs) is a one-line parameterization. Feature 3 (GC content) adds FASTA loading, GC computation, and new output columns.

**Tech Stack:** Python 3, BioPython SeqIO, SQLite3, argparse

---

### Task 1: Tunable max-target-seqs in align.py

**Files:**
- Modify: `alienist/align.py:22-24` (argparse), `alienist/align.py:55` (command construction)

- [ ] **Step 1: Add CLI argument**

In `alienist/align.py`, after the `--evalue` argument (line 24), add:

```python
argparser.add_argument('--max_target_seqs',required=False,default=25,type=int,help='Maximum number of target sequences per query to report. Set to 0 for exhaustive search (default: 25)')
```

After `evalue_threshold = args.evalue` (line 35), add:

```python
max_target_seqs = args.max_target_seqs
if max_target_seqs == 0:
    max_target_seqs = 999999999
```

- [ ] **Step 2: Wire into DIAMOND command**

Replace the hardcoded `'--max-target-seqs','999999999'` in the command list (line 55) with:

```python
'--max-target-seqs',str(max_target_seqs),
```

- [ ] **Step 3: Verify syntax**

Run: `python3 -m py_compile alienist/align.py`
Expected: no output (success)

- [ ] **Step 4: Verify help text**

Run: `python3 alienist/align.py --help`
Expected: shows `--max_target_seqs` with default 25

- [ ] **Step 5: Commit**

```bash
git add alienist/align.py
git commit -m "feat: add tunable --max_target_seqs parameter to align step

Default changed from exhaustive (999999999) to 25. Users can pass
--max_target_seqs 0 for exhaustive search (old behavior)."
```

---

### Task 2: Add gc_content function to global_functions.py

**Files:**
- Modify: `alienist/global_functions.py` (append new function)

- [ ] **Step 1: Add gc_content function**

Append to `alienist/global_functions.py` after the `init` function (after line 93):

```python
### GC content
def gc_content(sequence):
    """Compute GC fraction of a nucleotide sequence. Ambiguous bases (N) are excluded."""
    seq = str(sequence).upper()
    gc = seq.count('G') + seq.count('C')
    total = len(seq) - seq.count('N')
    if total == 0:
        return 0.0
    return round(gc / total, 4)
###/
```

- [ ] **Step 2: Quick test**

Run: `python3 -c "import sys; sys.path.insert(0,'alienist'); import global_functions; print(global_functions.gc_content('ATGCGCNN')); print(global_functions.gc_content('ATATAT')); print(global_functions.gc_content('NNN'))"`

Expected output:
```
0.6667
0.0
0.0
```

- [ ] **Step 3: Commit**

```bash
git add alienist/global_functions.py
git commit -m "feat: add gc_content utility function"
```

---

### Task 3: GC content analysis in parse.py

**Files:**
- Modify: `alienist/parse.py:46-47` (argparse), `alienist/parse.py:61-62` (variable assignment), `alienist/parse.py:~270` (FASTA loading), `alienist/parse.py:912-927` (insertion saving), `alienist/parse.py:1171-1176` (output header), `alienist/parse.py:1297-1303` (output writing)

- [ ] **Step 1: Add --query CLI argument**

In `alienist/parse.py`, after the `--min_ins_del_size` argument (line 47), add:

```python
argparser.add_argument('--query',required=False,default=None,help='Path to query FASTA file. When provided, enables GC content analysis of detected insertions')
```

After `min_ins_del_size = args.min_ins_del_size` (line 62), replace `fasta_query_file = None` with:

```python
fasta_query_file = args.query
```

- [ ] **Step 2: Load FASTA sequences after metadata loading**

In `alienist/parse.py`, after the metadata validation block (after line 265, the `sys.exit()` from ID count mismatch check), add:

```python
### Load query FASTA for GC content analysis (optional)
query_sequences = {}
if fasta_query_file:
    if not os.path.exists(fasta_query_file):
        print(f'WARNING: Could not locate query FASTA file at path: {fasta_query_file}')
        print('GC content analysis will be skipped')
    else:
        print('Loading query FASTA for GC content analysis...',flush=True)
        for record in SeqIO.parse(fasta_query_file, 'fasta'):
            query_sequences[record.id] = record.seq
        print(f'Loaded {len(query_sequences)} sequences from query FASTA')
###/
```

- [ ] **Step 3: Add GC computation to insertion saving**

In `alienist/parse.py`, find the section where large insertions are saved (around line 912-927). After each `tmp_save` dict is built for both `INS_large` and `INS_large_identified`, add GC content fields.

Replace the block from `# save large insertions` (line 912) through `#/` (line 927) with:

```python
            # save large insertions
            for ins_range_enum,ins_range in enumerate(large_inses):
                tmp_save = {'qcoords':ins_range,'len':ins_range[1]['seq1_end']-ins_range[1]['seq1_start']+1,'called_within':diamond_idx}
                # compute GC content if query FASTA available
                if query_sequences:
                    qname = diamond_entry['qname']
                    ins_start = ins_range[1]['seq1_start']
                    ins_end = ins_range[1]['seq1_end']
                    if qname in query_sequences and ins_start < len(query_sequences[qname]) and ins_end <= len(query_sequences[qname]):
                        ins_seq = query_sequences[qname][ins_start:ins_end]
                        tmp_save['insertion_gc'] = global_functions.gc_content(ins_seq)
                        tmp_save['host_gc'] = global_functions.gc_content(query_sequences[qname])
                        tmp_save['gc_deviation'] = round(tmp_save['insertion_gc'] - tmp_save['host_gc'], 4)
                #/
                # if there was no info about what was inserted, then save it and move on
                if not ins_range_enum in ins_ranges_insertions:
                    INS_large.append(tmp_save)
                #/
                # check if there is data about what was inserted
                if ins_range_enum in ins_ranges_insertions:
                    tmp_save['called_from'] = ins_ranges_insertions[ins_range_enum]['winner']['idx']
                    tmp_save['insertion'] = ins_ranges_insertions[ins_range_enum]['winner']['sID']
                    tmp_save['insertion_data'] = ins_ranges_insertions[ins_range_enum]['winner']
                    tmp_save['insertion_ident'] = ins_ranges_insertions[ins_range_enum]['ident']
                    INS_large_identified.append(tmp_save)
                #/
            #/
```

- [ ] **Step 4: Add GC columns to .ins.tsv header**

In `alienist/parse.py`, find the `.ins.tsv` header (lines 1171-1174). Replace:

```python
    header = ['ins_name','ins_site','ins_loci_name','ins_loci_coordinates',
              'ins_family','ins_genus','ins_lineage','ins_name','ins_taxid',
              'target_family','target_genus','target_lineage','target_name','target_taxid','foreign_insertion',
              'identity_global','alen_AA','alen_nucl']
```

With:

```python
    header = ['ins_name','ins_site','ins_loci_name','ins_loci_coordinates',
              'ins_family','ins_genus','ins_lineage','ins_name','ins_taxid',
              'target_family','target_genus','target_lineage','target_name','target_taxid','foreign_insertion',
              'identity_global','alen_AA','alen_nucl',
              'insertion_gc','host_gc','gc_deviation']
```

- [ ] **Step 5: Add GC values to .ins.tsv data rows**

In `alienist/parse.py`, find the insertion write block (around line 1297-1303). Replace the writeArr construction:

```python
                writeArr = [ insertion_name,insertion_site_name,qname,qcoords_format,
                            ins_family,ins_genus,ins_lineage,ins_taxid_name,ins_taxid,
                            target_family,target_genus,target_lineage,target_taxid_name,target_taxid,
                            ins_and_target_different_family,ident,alen_AA,alen_nucl ]
```

With:

```python
                ins_gc = INS.get('insertion_gc','')
                host_gc = INS.get('host_gc','')
                gc_dev = INS.get('gc_deviation','')
                writeArr = [ insertion_name,insertion_site_name,qname,qcoords_format,
                            ins_family,ins_genus,ins_lineage,ins_taxid_name,ins_taxid,
                            target_family,target_genus,target_lineage,target_taxid_name,target_taxid,
                            ins_and_target_different_family,ident,alen_AA,alen_nucl,
                            ins_gc,host_gc,gc_dev ]
```

- [ ] **Step 6: Verify syntax**

Run: `python3 -m py_compile alienist/parse.py`
Expected: no output (success)

- [ ] **Step 7: Commit**

```bash
git add alienist/parse.py
git commit -m "feat: add GC content analysis for detected insertions

When --query FASTA is provided, computes insertion_gc, host_gc, and
gc_deviation for each large insertion. Adds three columns to .ins.tsv.
Gracefully degrades when --query is not provided."
```

---

### Task 4: Generic TSV metadata loader in parse.py

**Files:**
- Modify: `alienist/parse.py:44-45` (argparse), `alienist/parse.py:~113-126` (format detection), `alienist/parse.py:~163-260` (metadata loading)

- [ ] **Step 1: Add --metadata_format CLI argument**

In `alienist/parse.py`, after the `--do_not_split_id` argument (line 42), add:

```python
argparser.add_argument('--metadata_format',required=False,default='auto',choices=('auto','uniprot_dat','uniprot_sql','tsv'),help='Format of the metadata database file. "auto" detects by file extension: .sql=uniprot_sql, .dat/.dat.gz=uniprot_dat, .tsv/.txt=tsv (default: "auto")')
```

After `do_not_split_id = args.do_not_split_id` (line 58), add:

```python
metadata_format = args.metadata_format
```

- [ ] **Step 2: Update format detection logic**

Replace the format detection block (lines 113-126) with:

```python
### Determine database format
database_format = metadata_format # 'auto', 'uniprot_dat', 'uniprot_sql', 'tsv'
if database_format == 'auto':
    if swissprot_db_file.endswith('.sql'):
        database_format = 'uniprot_sql'
    elif swissprot_db_file.endswith('.tsv') or swissprot_db_file.endswith('.txt'):
        database_format = 'tsv'
    else:
        # try SQL detection for .dat/.dat.gz or unknown extensions
        try:
            print('Checking if database is SQL formatted')
            conn = sqlite3.connect(swissprot_db_file)
            cursor = conn.cursor()
            cursor.execute("SELECT name FROM sqlite_master WHERE type='table';")
            conn.close()
            database_format = 'uniprot_sql'
            print('SQL format detected')
        except:
            print('Database does not seem to be SQL formatted, will proceed assuming it is the native uniprot .dat file format')
            database_format = 'uniprot_dat'
print(f'Using metadata format: {database_format}')
###/
```

- [ ] **Step 3: Add TSV loading path**

After the existing `database_is_sql == False` block (after line 259, `print('... done!')`), and before the ID count validation (line 262), add the TSV loading block. Also update the conditional guards on the existing blocks.

Replace `if database_is_sql == True:` (line 166) with `if database_format == 'uniprot_sql':` and replace `if database_is_sql == False:` (line 215) with `elif database_format == 'uniprot_dat':`.

After the `uniprot_dat` block's closing `###/`, add:

```python
## If database is TSV format
elif database_format == 'tsv':
    print('Parsing TSV metadata file')
    # open file handle
    tsv_fo = None
    if swissprot_db_file.endswith('.gz'):
        tsv_fo = gzip.open(swissprot_db_file,'rt')
    else:
        tsv_fo = open(swissprot_db_file,'r')
    #/
    # parse file
    header_line = tsv_fo.readline().strip('\n').split('\t')
    # validate required columns
    required_columns = {'id','taxonomy_id','organism','organism_classification','sequence_length'}
    missing_columns = required_columns - set(header_line)
    if missing_columns:
        print(f'ERROR: TSV metadata file is missing required columns: {missing_columns}')
        print(f'Required columns: {required_columns}')
        print(f'Found columns: {set(header_line)}')
        print('Terminating!')
        sys.exit()
    #/
    # get column indices
    col_idx = {col: idx for idx, col in enumerate(header_line)}
    #/
    # read data
    swissprot_ids_not_imported = set()
    for line in tsv_fo:
        fields = line.strip('\n').split('\t')
        sID = fields[col_idx['id']]
        # check if this ID had an alignment to it
        if sID not in swissprot_ids_to_import:
            swissprot_ids_not_imported.add(sID)
            continue
        #/
        # check for duplicates
        if sID in swissprot_data:
            print(f'WARNING: duplicate entry for ID {sID} in TSV metadata. Skipping.')
            continue
        #/
        # parse organism_classification from semicolon-separated to list
        org_class_raw = fields[col_idx['organism_classification']]
        org_class = [x.strip() for x in org_class_raw.split(';') if x.strip()]
        #/
        # save
        swissprot_data[sID] = {
            'entry_name': sID,
            'taxonomy_id': int(fields[col_idx['taxonomy_id']]),
            'organism': fields[col_idx['organism']],
            'organism_classification': org_class,
            'sequence_length': int(fields[col_idx['sequence_length']])
        }
        #/
    #/
    # close
    tsv_fo.close()
    #/
    print(f'Imported {len(swissprot_data)} entries from TSV metadata, skipped {len(swissprot_ids_not_imported)} without alignments')
##/
```

- [ ] **Step 4: Remove old database_is_sql variable**

Remove the `database_is_sql = None` line (line 114 in original) since we now use `database_format` instead. The variable is no longer referenced.

- [ ] **Step 5: Verify syntax**

Run: `python3 -m py_compile alienist/parse.py`
Expected: no output (success)

- [ ] **Step 6: Verify help text**

Run: `python3 alienist/parse.py --help`
Expected: shows `--metadata_format` with choices auto/uniprot_dat/uniprot_sql/tsv

- [ ] **Step 7: Commit**

```bash
git add alienist/parse.py
git commit -m "feat: add generic TSV metadata format support

Users can now provide metadata as a tab-separated file with columns:
id, taxonomy_id, organism, organism_classification, sequence_length.
This enables use of non-UniProt databases (RefSeq, custom collections).
Format auto-detected by file extension or set via --metadata_format."
```

---

### Task 5: End-to-end verification

**Files:** None (read-only verification)

- [ ] **Step 1: Verify all files compile**

Run:
```bash
python3 -m py_compile alienist/align.py && python3 -m py_compile alienist/parse.py && python3 -m py_compile alienist/global_functions.py && echo "All OK"
```
Expected: `All OK`

- [ ] **Step 2: Verify CLI help for all modified commands**

Run:
```bash
python3 alienist/align.py --help
python3 alienist/parse.py --help
```

Expected: Both show all new arguments with correct defaults:
- align.py: `--max_target_seqs` (default 25), `--sensitivity` (default sensitive), `--evalue` (default 1e-5)
- parse.py: `--metadata_format` (default auto), `--expected_ident` (default 90), `--min_ins_del_size` (default 100), `--query` (optional)

- [ ] **Step 3: Test GC content function**

Run:
```bash
python3 -c "
import sys; sys.path.insert(0,'alienist')
import global_functions
# pure GC
assert global_functions.gc_content('GCGC') == 1.0
# pure AT
assert global_functions.gc_content('ATAT') == 0.0
# mixed
assert global_functions.gc_content('ATGC') == 0.5
# with N
assert global_functions.gc_content('ATGCNN') == 0.5
# empty / all N
assert global_functions.gc_content('NNN') == 0.0
assert global_functions.gc_content('') == 0.0
print('All GC content tests passed')
"
```

Expected: `All GC content tests passed`
