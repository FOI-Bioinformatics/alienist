#!/usr/bin/env python3

import os
import sys
import argparse
import re
import gzip
import sqlite3
import json
import ast
from Bio import SwissProt
from Bio import SeqIO
from statistics import mean,median,stdev

import global_functions


"""
#Expected DIAMOND columns:

# Using outfmt 6:
qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped

# Example DIAMOND command:
diamond blastx --db ../DIAMOND_DB/uniprot_sprot.dmnd --query GCF_016604535.1_wInsert.fasta --max-target-seqs 999999999 --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped  --out GCF_016604535.1_wInsert.diamond.out
"""


software_description = '''
                        Classify contigs against UniProt to determine organism and detect foriegn sequences
                        '''

### Parse input arguments
## setup
argparser = argparse.ArgumentParser(description=software_description)

argparser.add_argument('-i','--input',required=True,help='Path to diamond output file')
argparser.add_argument('-s','-db','--db','--database','--swissprot',required=True,help='Path to swissprot/uniprot data file (e.g. "uniprot_sprot.dat" or "uniprot_sprot.sql")')
argparser.add_argument('-o','--output',required=True,help='Path to output folder')
argparser.add_argument('-b','--basename',required=False,default='out',help='Basename for output files (default: "out")')

argparser.add_argument('--do_not_split_id',required=False,default=False,action='store_true',help='If specified, will not split entry name by "|" in metadata. In UniProt, the sequence identifier (.faa) is a subset of the entry_name field. When using custom metadata, use this flag if your sequence collection have "|" signs in sequence headers (default: off)')

argparser.add_argument('--metadata_format',required=False,default='auto',choices=('auto','uniprot_dat','uniprot_sql','tsv'),help='Format of the metadata database file. "auto" detects by file extension: .sql=uniprot_sql, .dat/.dat.gz=uniprot_dat, .tsv/.txt=tsv (default: "auto")')

argparser.add_argument('--identity_key',required=False,default='ident_protein',choices=('ident_query','ident_protein'),help='[DO NOT USE: Experimental for read-input] Identity strategy to use (default: "ident_protein")')

argparser.add_argument('--expected_ident',required=False,default=90,type=float,help='Minimum identity threshold for organism assignment (default: 90)')
argparser.add_argument('--min_ins_del_size',required=False,default=100,type=int,help='Minimum size in base pairs to classify an insertion/deletion as "large" (default: 100)')
argparser.add_argument('--query',required=False,default=None,help='Path to query FASTA file. When provided, enables GC content analysis of detected insertions')

##/
## parse input
args = argparser.parse_args()

diamond_file_path = args.input
swissprot_db_file = args.db
output_basename = args.basename
output_path = args.output

do_not_split_id = args.do_not_split_id

metadata_format = args.metadata_format

identity_key_to_use = args.identity_key
expected_ident = args.expected_ident
min_ins_del_size = args.min_ins_del_size

fasta_query_file = args.query
##/
## Validate
# database file
if not os.path.exists(swissprot_db_file):
    print(f'Could not locate database file at path {swissprot_db_file}')
    print('Terminating!')
    sys.exit()
#/
# diamond alignment file
if not os.path.exists(diamond_file_path):
    print(f'Could not locate diamond alignment file at path {diamond_file_path}')
    print('Terminating!')
    sys.exit()
#/
##/
###/


""" SWISSDB ENTRIES (entries on rows)
Line code	Content	Occurrence in an entry
ID	Identification	Once; starts the entry
AC	Accession number(s)	Once or more
DT	Date	Three times
DE	Description	Once or more
GN	Gene name(s)	Optional
OS	Organism species	Once or more
OG	Organelle	Optional
OC	Organism classification	Once or more
OX	Taxonomy cross-reference	Once
OH	Organism host	Optional
RN	Reference number	Once or more
RP	Reference position	Once or more
RC	Reference comment(s)	Optional
RX	Reference cross-reference(s)	Optional
RG	Reference group	Once or more (Optional if RA line)
RA	Reference authors	Once or more (Optional if RG line)
RT	Reference title	Optional
RL	Reference location	Once or more
CC	Comments or notes	Optional
DR	Database cross-references	Optional
PE	Protein existence	Once
KW	Keywords	Optional
FT	Feature table data	Once or more in Swiss-Prot, optional in TrEMBL
SQ	Sequence header	Once
(blanks)	Sequence data	Once or more
//	Termination line	Once; ends the entry
"""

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

### Parse uniprot database
## Pre-parse diamond-file to know which swissprot IDs to import
print('Pre-checking which Uniprot IDs to import...',flush=True)
swissprot_ids_to_import = set()

# open file handle
fo = None
if diamond_file_path.endswith('.gz'):
    fo = gzip.open(diamond_file_path,'rt')
else:
    fo = open(diamond_file_path,'r')
#/
# read file
for ln,line in enumerate(fo):
    # parse line (rname and qname here refers to swissprot reference name and contig queries)
    line = line.strip('\n')
    line = line.split('\t')
    qname,rname,perc_ident,alen,num_MM,num_GO,qstart,qend,rstart,rend,evalue,bitscore,reported_strand,qseq,rseq = line
    
    # get the sID from rname
    sID = rname.split('|')[-1] # the sID is the last entry in e.g. "sp|Q9HI70|NDRZ_THEAC"
    
    if do_not_split_id: # check if the user has custom dataset with "|" signs in the .faa sequence header
        sID = rname
    #/
    
    swissprot_ids_to_import.add(sID)
#/
# close file
fo.close()
#/

print('Number of swissprot IDs to import determined at '+str(len(swissprot_ids_to_import)))
##/

swissprot_data = {}

## If database IS sql, parse .sql file
if database_format == 'uniprot_sql':
    # open db handle
    conn = sqlite3.connect(swissprot_db_file)
    cursor = conn.cursor()
    #/
    
    # SQL query+execute for all input (in batches to prevent sql overflow)
    batch_size = 10000 # do this many queries per batch
    for i in range(0,len(swissprot_ids_to_import)+batch_size,batch_size):
        # get query subset
        ids_to_query = list(swissprot_ids_to_import)[i:i+batch_size]
        if not ids_to_query: continue # skip if empty; subset is out of range
        #/
        
        # execute sqlite query
        query = f'''
                 SELECT
                     entry_name, taxonomy_id, organism, organism_classification, sequence_length
                 FROM
                     uniprot
                 WHERE
                     entry_name IN ({",".join(["?"]*len(ids_to_query))})
                '''
        
        cursor.execute(query, list(ids_to_query))
        #/
        # parse results
        results = cursor.fetchall()
        for result in results:
            entry_name, taxonomy_id, organism, organism_classification, sequence_length = result
            swissprot_data[entry_name] = {}
            swissprot_data[entry_name]['entry_name'] = entry_name
            swissprot_data[entry_name]['taxonomy_id'] = int(taxonomy_id)
            swissprot_data[entry_name]['organism'] = organism
            try:
                swissprot_data[entry_name]['organism_classification'] = json.loads(organism_classification) # parse string as array
            except:
                swissprot_data[entry_name]['organism_classification'] = ast.literal_eval(organism_classification) # parse string as array
            swissprot_data[entry_name]['sequence_length'] = sequence_length
        #/
        
    #/
    
    # close
    conn.close()
    #/
##/

## If database was NOT sql, parse .dat file
elif database_format == 'uniprot_dat':
    ## Import Swissprot db (should be compiled to SQLite database later)
    print('Parsing Uniprot DB-file')
    
    # open file handle
    swissdb_fo_raw = None
    if swissprot_db_file.endswith('.gz'):
        swissdb_fo_raw = gzip.open(swissprot_db_file,'rt')
    else:
        swissdb_fo_raw = open(swissprot_db_file,'r')
    #/
    # parse file
    swissdb_fo = SwissProt.parse(swissdb_fo_raw)
    swissprot_data = {} # swissprot_id -> data
    swissprot_ids_not_imported = set() # for IDE stats
    for entry in swissdb_fo:
        sID = entry.entry_name
        
        # check if this swissprot had an alignment to it
        if not sID in swissprot_ids_to_import:
            swissprot_ids_not_imported.add(sID)
            continue
        #/
        
        # check if this swissprot id was already added
        if sID in swissprot_data:
            print('WARNING: already had an entry for swissprot entry_name (ID) '+sID+'. This is not expected')
            print('Terminating!')
            sys.exit()
        #/
        
        # save everything
        swissprot_data[sID] = entry.__dict__
        #/
        
        ## correct TAXID (from list to int)
        swissprot_data[sID]['taxonomy_id'] = int(swissprot_data[sID]['taxonomy_id'][0])
        ##/
    #/
    # close file handle
    swissdb_fo_raw.close()
    #/
    print('... done!')
    print('Imported '+str(len(swissprot_data))+' swissprot entries and skipped '+str(len(swissprot_ids_not_imported))+' that did not have an alignment')
    ##/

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
###/

# Check that number of ids to import equals to the number returned (i.e. does the SQL query truncate on very long "swissprot_ids_to_import" lists?)
if not len(swissprot_ids_to_import) == len(swissprot_data):
    print(f'WARNING: The number of IDs queried does not match the number returned (N={len(swissprot_ids_to_import)} vs. N={len(swissprot_data)}). If you use custom metadata and your .faa sequences have "|" signs in the header, try again using --do_not_split_id flag')
    sys.exit()
#/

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

### restructure swissprot_data by target organism
if 0 and 'IDE':
    organism_swissprots = {} # organism -> swissprot data
    for sID,sEntry in swissprot_data.items():
        taxid = sEntry['taxonomy_id'][0]
        if taxid == '401614':
            global_functions.init(organism_swissprots,taxid,[])
            organism_swissprots[taxid].append(sEntry)
###/

### Import ctgs for lengths
qlens = {}
if fasta_query_file:
    print('IDE OPTIONAL IMPORT OF QUERY FASTA. NOT USED AS OF NOW')
    ctg_lens = {}
    with open(fasta_query_file, 'r') as ctg_fasta_fo:
        for record in SeqIO.parse(ctg_fasta_fo, 'fasta'):
            ctg_lens[record.id] = len(record.seq)
###/

### Parse DIAMOND output
print('Parsing DIAMOND output')
# open file handle
fo = None
if diamond_file_path.endswith('.gz'):
    fo = gzip.open(diamond_file_path,'rt')
else:
    fo = open(diamond_file_path,'r')
#/
# parse file
diamond_idx_hits = {} # idx -> diamond entry
num_in_DB = 0
num_not_in_DB = 0
return_counts = {}
for ln,line in enumerate(fo):
    # parse line (rname and qname here referens to swissprot reference name and contig queries)
    line = line.strip('\n')
    line = line.split('\t')
    qname,rname,perc_ident,alen,num_MM,num_GO,qstart,qend,rstart,rend,evalue,bitscore,reported_strand,qseq,rseq = line
    
    perc_ident = float(perc_ident)
    alen,num_MM,num_GO = map(int,[alen,num_MM,num_GO])
    qstart,qend,rstart,rend = map(int,[qstart,qend,rstart,rend])
    evalue = float(evalue)
    bitscore = float(bitscore)
    #/
    # check if correct coords/seq for strand
    strand = '+'
    tmp_qstart = qstart
    tmp_qend = qend
    if tmp_qstart > tmp_qend:
        strand = '-'
        qstart = tmp_qend
        qend = tmp_qstart
        
        rseq = rseq[::-1]
        qseq = qseq[::-1]
        
    if not strand == reported_strand: # ensure that this logic match diamond output
        print('Strands do not match!')
    #/
    # get the sID from rname
    sID = rname.split('|')[-1] # the sID is the last entry in e.g. "sp|Q9HI70|NDRZ_THEAC"
    if do_not_split_id: # check if the user has custom dataset with "|" signs in the .faa sequence header
        sID = rname
    #/
    # verify that sID exists in database
    if not sID in swissprot_data:
        print('WARNING: did not find swissprot ID in the database: '+sID)
        print('Will pretend that this did not happen and moving on...')
        num_not_in_DB += 1
        continue
    else:
        num_in_DB += 1
    #/
    # get some swissprot data
    sID_data = swissprot_data[sID]
    rlen = sID_data['sequence_length'] # length of protein in swissdb
    organism = sID_data['organism']
    
    taxid = sID_data['taxonomy_id']
    #/
    # compute aln_fraction
    aln_frac = alen/rlen
    #/
    # compute identity based on mismatches and without gaps (gaps can be inserted sequences and an insertion of e.g. 1kbp will drastically reduce the reported "perc_ident")
    ident_MM = ((alen - num_MM) / alen ) * 100
    #/
    # compute identity to overall protein, i.e. partial matches will recieve great punishment for not covering the full protien
    ident_protein = min(aln_frac,1) * ident_MM  # use "min" to never give bonuses to inserted sequences (it will increase the rcoords span and thus the "r_aln_frac" becomes >1)
    #/
    # compute identity to overall query (will try to see if this works in a read-input strategy)
    qlen = -1
    if qname in qlens:
        qlen = qlens[qname]
    q_aln_frac = (alen*3)/qlen # multiply by 3 to convert alen from AA (rlen) to nucleotide (qlen)
    ident_query = min(q_aln_frac,1) * ident_MM
    #/
    # compute number of base pairs excluding gaps (insertion/deletion)
    numBP_aligned_noGaps = 0
    numBP_gaps = 0
    q_numBP_gaps = 0
    r_numBP_gaps = 0
    for enum,qletter in enumerate(qseq):
        rletter = rseq[enum]
        # add numBP if there is not a gap on reference (insertion call) and not a gap on query (deletion call)
        if qletter != '-' and rletter != '-':
            numBP_aligned_noGaps += 1
        else:
            numBP_gaps += 1
            if qletter == '-':
                q_numBP_gaps += 1
            if rletter == '-':
                r_numBP_gaps += 1
        #/
    #/
    # save
    tmp_save = {'qname':qname,'qcoords':[qstart,qend],
                'sID':sID,'rname':rname,'rcoords':[rstart,rend],
                'perc_ident':perc_ident,'num_MM':num_MM,'num_GO':num_GO,
                'ident_MM':ident_MM,'ident_protein':ident_protein,'ident_query':ident_query,
                'alen':alen, 'r_aln_frac':aln_frac,'strand':strand,
                'numBP_aligned_noGaps':numBP_aligned_noGaps,'numBP_gaps':numBP_gaps,
                'r_numBP_gaps':r_numBP_gaps,'q_numBP_gaps':q_numBP_gaps,
                'eval':evalue,'bitscore':bitscore,
                'idx':'diamond:'+str(ln),
                'taxid':taxid,'organism':organism,
                'rseq':rseq,'qseq':qseq}
    
    diamond_idx_hits[tmp_save['idx']] = tmp_save
    #/
#/
# close file
fo.close()
#/
print('... done! Parsed '+str(num_in_DB)+' entries')
###/

### Generate auxillary data: (*) taxid<->organism, (*) organism<->taxid maps, (*) taxonomy, saved as taxid -> sID_entry. Can parse taxlevel/lineage from sID_entry['organism_classification']
taxid2organism = {}
organism2taxid = {}
taxids_sID_entry = {}
for entry_idx,entry in diamond_idx_hits.items():
    # get taxid/organism
    taxid = entry['taxid']
    organism = entry['organism']
    taxid2organism[taxid] = organism
    organism2taxid[organism] = taxid
    #/
    # save pointer to sID entry (e.g. for taxonomy) for taxid
    if not taxid in taxids_sID_entry:
        taxids_sID_entry[taxid] = swissprot_data[entry['sID']]
    #/

lineages_data = {} # lineage_entry -> upstream linages, e.g. "francisella" -> francisellaceae,...,bacteria,root
for sID in swissprot_data.values():
    lineage = sID['organism_classification']
    
    for idx,organism in enumerate(lineage):
        upstream_lineage = ', '.join(lineage[:idx])
        
        # save
        if not organism in lineages_data:
            lineages_data[organism] = upstream_lineage
        #/
###/

### Group diamond-entry-idx per organism and per contig
ctg_diamond_idxs = {}
organism_diamond_idxs = {}
for entry_idx,entry in diamond_idx_hits.items():
    ctg = entry['qname']
    organism = entry['organism']
    
    global_functions.init(ctg_diamond_idxs,ctg,set())
    ctg_diamond_idxs[ctg].add(entry_idx)
    
    global_functions.init(organism_diamond_idxs,organism,set())
    organism_diamond_idxs[organism].add(entry_idx)
###/

### Per contig, find best assigned organism (one winner) or if there are multiple organisms (secondary candidates exist).
## pre: compute overall (1) identity and (2) numBP across all contigs (will be used e.g. sorting variable below to discriminate between highly similar sequences at each contig)
taxids_ident_tot = {}
taxids_numBP_mapped_tot = {}
taxids_numBP_mapped_per_ctg = {}
taxids_ident_tot_per_ctg = {}
for diamond_idx,diamond_entry in diamond_idx_hits.items():
    taxid = diamond_entry['taxid']
    ident = diamond_entry[identity_key_to_use]
    numBP_mapped = diamond_entry['numBP_aligned_noGaps']
    ctg = diamond_entry['qname']
    
    # save1
    global_functions.init(taxids_ident_tot,taxid,[])
    taxids_ident_tot[taxid].append(ident)
    #/
    # save2
    global_functions.init(taxids_numBP_mapped_tot,taxid,0)
    taxids_numBP_mapped_tot[taxid] += numBP_mapped
    #/
    # save3
    global_functions.init(taxids_numBP_mapped_per_ctg,taxid,{})
    global_functions.init(taxids_numBP_mapped_per_ctg[taxid],ctg,0)
    taxids_numBP_mapped_per_ctg[taxid][ctg] += numBP_mapped
    #/
    # save4
    global_functions.init(taxids_ident_tot_per_ctg,taxid,{})
    global_functions.init(taxids_ident_tot_per_ctg[taxid],ctg,[])
    taxids_ident_tot_per_ctg[taxid][ctg].append(ident)
    #/
##/

## Function to execute strategy
def get_winner(input_diamond_idxs,expected_ident=90,ident_ignore_thresh=0,exclude_ranges_with_taxids=set(),sort_method='number'):
    """
    Arguments:
        input_diamond_idxs: The input alignment indexes to assign "winner organism"
        expected_ident: When performing final candidate assignment, give the expected similarity. This prevents "blurring out" in regions where poor alignments exist.
        ident_ignore_thresh: Ignore alignments below this identity. Used to filter out very poor alignments. In the default case, this variable can be left untouched. Particularly relevant when using sort_method='identity'
        exclude_ranges_with_taxids: taxids of which the alignment query coordinate ranges should be excluded. I.e., the winner of a previous run can be input to discover best hits to other organisms.
        sort_method: sorting method to use, by number of proteins assigned or by identity to _whole_ protein
    """
    
    ## Determine sorting method to use
    if sort_method == 'number':
        def sort_method_function(entry):
            # number of proteins, mean protein identity, numBP mapped in total
            return (len(entry[1]),mean(entry[1]),taxids_numBP_mapped_tot[entry[0]])
        
    elif sort_method == 'identity':
        def sort_method_function(entry):
            # mean protein identity, number of proteins, numBP mapped in total
            return (mean(entry[1]),len(entry[1]),taxids_numBP_mapped_tot[entry[0]])
    ##/
    
    ## Get secondary candidates (overlapranges, look outside top candidate)
    # init qRanges
    qname_qRanges = {} # qname -> ranges of query coordinates
    for diamond_idx in input_diamond_idxs:
        diamond_entry = diamond_idx_hits[diamond_idx]
        taxid = diamond_entry['taxid']
        qcoords = diamond_entry['qcoords']
        qname = diamond_entry['qname']
        ident = diamond_entry[identity_key_to_use]
        rname = diamond_entry['rname']
        
        # check if user wants to filter out very poor alignments
        if ident < ident_ignore_thresh: continue
        #/
        
        global_functions.init(qname_qRanges,qname,[])
        qname_qRanges[qname].append([qcoords[0],diamond_idx,qcoords[-1]])
    #/
    # compute overlaps, find secondary taxids
    exclude_ranges = {} # qname -> ranges, keep track of which ranges were ignored due to input taxids to exclude
    taxids_hits_ranges = {} # taxid -> [qstart,qname,qend], keep taxid hits as arrays to make convenient sorting
    taxids_hits_idents = {} # taxid -> [rangee_ident]
    diamond_idxs_data_saved = set() # keep track of which diamond idxs have been counted already to not double-count indxs that span multiple ovlpRanges
    for qname,qRanges in qname_qRanges.items():
        qOvlps = global_functions.computeOvlpRanges_wIdxs(qRanges)
        for rangee in qOvlps:
            # sort rangee members by taxid
            taxid_diamond_idxs = {}
            for diamond_idx in rangee[1]:
                diamond_entry = diamond_idx_hits[diamond_idx]
                taxid = diamond_entry['taxid']
                global_functions.init(taxid_diamond_idxs,taxid,set())
                taxid_diamond_idxs[taxid].add(diamond_idx)
            #/
            # if rangee contains a taxid to exclude (i.e., a previous winner taxid), then save rangee at "exclude_ranges". chain to previous rangee if adjacent.
            if len(set(taxid_diamond_idxs).intersection(set(exclude_ranges_with_taxids))) > 0:
                if exclude_ranges and qname in exclude_ranges and exclude_ranges[qname][-1][-1] == rangee[0]: # chain to previous
                    exclude_ranges[qname][-1][-1] = rangee[-1]
                else: # else, start new
                    global_functions.init(exclude_ranges,qname,[])
                    exclude_ranges[qname].append([rangee[0],rangee[-1]])
                continue
            #/
            # save data
            for taxid,diamond_idxs in taxid_diamond_idxs.items():
                # get diamond entries
                diamond_entries = []
                for diamond_idx in diamond_idxs:
                    diamond_entries.append(diamond_idx_hits[diamond_idx])
                #/
                # if multiple diamond-entries exist for this taxid at this range then get the best alignment
                diamond_entry_select = sorted(diamond_entries,key=lambda x: x[identity_key_to_use],reverse=True)[0]
                ident = diamond_entry_select[identity_key_to_use]
                diamond_entry_select_idx = diamond_entry_select['idx']
                #/
                # save
                if not diamond_entry_select_idx in diamond_idxs_data_saved:
                    global_functions.init(taxids_hits_ranges,taxid,[])
                    taxids_hits_ranges[taxid].append([rangee[0],qname,rangee[-1]])
                    
                    global_functions.init(taxids_hits_idents,taxid,[])
                    taxids_hits_idents[taxid].append(ident)
                    
                    diamond_idxs_data_saved.add(diamond_entry_select_idx)
                #/
            #/
    #/
    # filter protein hits based on identity
    taxids_hits_idents_filt = {} # taxid -> [rangee ident]
    taxids_hits_ranges_filt = {} # taxid -> ranges
    for taxid,idents in taxids_hits_idents.items():
        # get filtered idents/ranges
        idents_filt = []
        ranges_filt = []
        for enum,ident in enumerate(idents):
            if ident > expected_ident:
                idents_filt.append(ident)
                
                rangee = taxids_hits_ranges[taxid][enum]
                ranges_filt.append(rangee)
        #/
        # save if there are valid entries
        if idents_filt:
            taxids_hits_idents_filt[taxid] = idents_filt
            taxids_hits_ranges_filt[taxid] = ranges_filt
        #/
    #/
    # calc numBP of filtered hits
    taxids_hits_numBPs_filt = {}
    for taxid,ranges in taxids_hits_ranges_filt.items():
        for rangee in ranges:
            global_functions.init(taxids_hits_numBPs_filt,taxid,0)
            taxids_hits_numBPs_filt[taxid] += rangee[-1]-rangee[0]
    #/
    # sort candidates, based on 1/ most proteins assigned, 2/ highest mean identity, 3/ highest overall metric (identity/numBP/whatever)
    candidates_sorted = sorted(taxids_hits_idents_filt.items(),key=sort_method_function,reverse=True)
    #/
    # return empty if there are no candidates
    if not candidates_sorted:
        return False
    #/
    # get best candidate
    candidate_winner = candidates_sorted[0][0]
    #/
    ## get ranges for candidate
    # init qranges
    qname_qRanges = {} # qname -> ranges of query coordinates
    for diamond_idx in input_diamond_idxs:
        diamond_entry = diamond_idx_hits[diamond_idx]
        taxid = diamond_entry['taxid']
        # skip this entry if it was not the ctg winner or part of previous winners (exclude-taxids)
        if not taxid == candidate_winner and not taxid in exclude_ranges_with_taxids: continue
        #/
        qcoords = diamond_entry['qcoords']
        global_functions.init(qname_qRanges,qname,[])
        qname_qRanges[qname].append([qcoords[0],diamond_idx,qcoords[-1]])
    #/
    # compute overlaps and get ranges for winner, excluding previous winners
    qRanges_winner = {} # qname -> ranges, save ranges where winner exists (without ranges of exclude-ranges, if exclude-taxids is supplied to function)
    diamond_idxs_winner = set() # save diamond_idxs of winner
    for qname,qRanges in qname_qRanges.items():
        qOvlps = global_functions.computeOvlpRanges_wIdxs(qRanges)
        for rangee in qOvlps:
            # sort rangee members by taxid
            taxid_diamond_idxs = {}
            for diamond_idx in rangee[1]:
                diamond_entry = diamond_idx_hits[diamond_idx]
                taxid = diamond_entry['taxid']
                global_functions.init(taxid_diamond_idxs,taxid,set())
                taxid_diamond_idxs[taxid].add(diamond_idx)
            #/
            # if rangee contains a taxid to exclude (i.e., a previous winner taxid) then skip
            if len(set(taxid_diamond_idxs).intersection(set(exclude_ranges_with_taxids))) > 0:
                continue
            #/
            # save data
            for taxid,diamond_idxs in taxid_diamond_idxs.items():
                ## save qRanges
                # check if chain to previous
                if qRanges_winner and qname in qRanges_winner and qRanges_winner[qname][-1][-1] == rangee[0]:
                    qRanges_winner[qname][-1][-1] = rangee[-1]
                #/
                # else, start new
                else:
                    global_functions.init(qRanges_winner,qname,[])
                    qRanges_winner[qname].append([rangee[0],rangee[-1]])
                #/
                ##/
                # Save diamond idxs
                diamond_idxs_winner.update(diamond_idxs)
                #/
                ## BUGCHECK: never expect a taxid that is not the winner here
                if not taxid == candidate_winner:
                    print('WARNING: While getting winner ranges and alignments, processed an entry from another taxid! This is not supposed to happen')
                    sys.exit()
                ##/
            #/
    #/
    # Compute number of base pairs for ranges
    qRanges_winner_numBP = 0
    for qname,ranges in qRanges_winner.items():
        for rangee in ranges:
            qRanges_winner_numBP += rangee[-1]-rangee[0]
    #/
    ##/
    if 1 and 'IDE':
        print(f'########## [get_winner] IDE PRINT. NUM RNAMES={len(qname_qRanges)},FIRST RNAME={list(qname_qRanges)[0]} #########')
        for enum,(k,v) in enumerate(candidates_sorted):
            print(len(v),taxid2organism[k],mean(v))
            if enum > 3: break
        print('###########################################')
    #/
    # compile return
    tmp_return = {'winner':candidate_winner,'ranges':qRanges_winner,'numBP':qRanges_winner_numBP,'diamond_idxs':diamond_idxs_winner}
    return tmp_return
    #/
##/


## Assign contigs with winner organisms (find best organism, mark regions as "taken", repeat until no new organisms are assigned)
ctgs_organisms_assignments_data = {} # ctg -> {'winners':organism->iteration,'data':organism->data,'iteration_organism':iteration->organism}
for ctg,diamond_idxs in ctg_diamond_idxs.items():
    ## IDE
    if 0:
        step1_multi = get_winner(ctg_diamond_idxs['NZ_JACVMB010000011.1'],expected_ident=90,ident_ignore_thresh=50,sort_method='number')
        step2_multi = get_winner(ctg_diamond_idxs['NZ_JACVMB010000011.1'],expected_ident=90,ident_ignore_thresh=50,exclude_ranges_with_taxids=set([step1_multi['winner']]))
        
        step1_multi_full = get_winner(set(diamond_idx_hits),expected_ident=90,ident_ignore_thresh=70,sort_method='identity')
        step2_multi_full = get_winner(set(diamond_idx_hits),expected_ident=90,ident_ignore_thresh=70,sort_method='identity',exclude_ranges_with_taxids=set([step1_multi_full['winner']]))
    ##/
    
    ## While new organisms are assigned, keep looping
    organisms_winners = {} # organism -> iteration, store which organisms were determined "winners" in any iteration
    organisms_winner_data = {} # organism -> winner_data [diamonx_idxs used, ranges used, numBP, etc]
    iterations_organisms = {} # iteration -> organism
    iteration = 0
    while True:
        # run assignments
        winner_data = get_winner(diamond_idxs,expected_ident=expected_ident,exclude_ranges_with_taxids=organisms_winners)
        #/
        # if empty, means we're done and break
        if not winner_data:
            break
        #/
        # Save
        organism_winner = winner_data['winner']
        organisms_winners[organism_winner] = iteration
        organisms_winner_data[organism_winner] = winner_data
        iterations_organisms[iteration] = organism_winner
        #/
        # iterate iteration
        iteration += 1
        #/
    ##/
    
    ## Save to outer
    ctgs_organisms_assignments_data[ctg] = {'winners':organisms_winners,'winners_data':organisms_winner_data,'iterations_organisms':iterations_organisms}
    ##/
##/
###/

### (1) Setup strategy to identify intra-protein insertions/deletions
#   (2) Setup strategy to identify which contigs have conflicting organism assignments [hypothesis: the dataset is a pool of genotypes, assembled to contigs]
#       Make it general so the full dataset can be input to check for conflicts between contigs [hypothesis: the dataset is an isolate]
#       Method: Use the 'organism_classification' field in swissprot data
#
#
###/

### (1) "Scan" winner diamond-idxs for deletions/insertions. For insertions, mark "small" ones and for "large" ones, get the coordinates fo the insertion and check if there is blast hits within those coordinates
large_INS_DEL_threshold = min_ins_del_size # numBP to classify "large" INS/DEL

INFO_small_dels_called = [] # str(ctg||del_enum)
INFO_large_dels_called = [] # str(ctg||del_enum)
INFO_small_ins_called = [] # str(ctg||ins_enum)
INFO_large_ins_called = [] # str(ctg||ins_enum)
INFO_large_ins_called_identified = [] # str(ctg||ins_enum) # save large inses where the inserted sequence "identified", i.e. mapped to a protein
for ctg,assignment_data in ctgs_organisms_assignments_data.items():
    ##
    ## Init placeholders for INS/DEL calls
    assignment_data['INS_short'] = []
    assignment_data['DEL_short'] = []
    assignment_data['DEL_large'] = []
    assignment_data['INS_large'] = []
    assignment_data['INS_large_identified'] = []
    ##/
    
    ## Function to call INS/DEL given alignmennt between two sequences
    def get_seq2_content_ranges_in_seq1_gaps(seq1,seq2,msa_base_coord=0,seq1_base_coord=0,seq2_base_coord=0):
        # This function will report the ranges where gaps exist in seq1 and sequence exists in seq2
        # Example: Call insertions into reference (seq1) of query (seq2). The return will be all query (seq2) coordinates with inserted sequence
        # If a base coordinate is not specified, the returned coordinates are relative to the alignment. Specify the base coordinate (e.g. query start) to get coordinates relative to the query
        # Example2: to call deletions, input query as seq1 and reference as seq2 "the reference inserts sequence into the query" == "the query deletes sequence from the reference"
        # The returned coordinates are (1) MSA-positions, (2) seq1/seq2 coordinates [optionally adjusted to an input base_coord]
        
        # run (example below with insertions called of seq2 into seq1)
        seq2_gap_content_ranges = [] # save start/stop of called insertions
        seq1_realpos = 0 # keep track of positions for seq1/seq2 without counting their gaps
        seq2_realpos = 0
        for enum,(nucl1,nucl2) in enumerate(zip(seq1,seq2)):
            # determine pos (note: we traverse amino acids so each AA compared means x3 nucleotides)
            pos = enum*3
            #/
            # add pos-count for seq1/seq2
            if nucl1 != '-': seq1_realpos += 3
            if nucl2 != '-': seq2_realpos += 3
            #/
            if nucl1 == '-':
                # check if extend a previous initiated INS pos
                if seq2_gap_content_ranges and (seq2_gap_content_ranges[-1][-1]+3) == pos:
                    seq2_gap_content_ranges[-1][-1] = pos
                    seq2_gap_content_ranges[-1][1]['seq1_end'] = seq1_realpos
                    seq2_gap_content_ranges[-1][1]['seq2_end'] = seq2_realpos
                #/
                # else, init new INS range (initiate it with qend in case the mismatch exist at alignment end)
                else:
                    seq2_gap_content_ranges.append([pos, {'seq1_start':seq1_realpos,'seq1_end':seq1_realpos,
                                                          'seq2_start':seq2_realpos,'seq2_end':seq2_realpos}, pos])
                #/
        #/
        # correct coordinates
        seq2_gap_content_ranges_coord_adjusted = []
        for rangee in seq2_gap_content_ranges:
            # update MSA rangee (fix end pos in MSA-pos)
            rangee_adjusted = [rangee[0]+msa_base_coord, rangee[1], rangee[-1]+msa_base_coord+2] # add +2 on the end since that amino acid coordinate spans x3 nucleotides and not x1 (need to add x2 more)
            #/
            # update "realposes"
            if seq1_base_coord:
                rangee_adjusted[1]['seq1_start'] = rangee[1]['seq1_start']+seq1_base_coord
                rangee_adjusted[1]['seq1_end'] = rangee[1]['seq1_end']+seq1_base_coord
                if rangee_adjusted[1]['seq1_end'] != rangee_adjusted[1]['seq1_start']:      rangee_adjusted[1]['seq1_end'] += 2 # only add +2 if the content-range of seq2 into seq1 also deleted something in seq1
            if seq2_base_coord:
                rangee_adjusted[1]['seq2_start'] = rangee[1]['seq2_start']+seq2_base_coord
                rangee_adjusted[1]['seq2_end'] = rangee[1]['seq2_end']+seq2_base_coord+2
            #/
            
            seq2_gap_content_ranges_coord_adjusted.append(rangee_adjusted)
        #/
        return seq2_gap_content_ranges_coord_adjusted
    ##/
    ## Run (1)
    for iteration,organism in assignment_data['iterations_organisms'].items():
        # get data for organism at this iteration
        organism_winner_data = assignment_data['winners_data'][organism]
        #/
        ## Traverse diamond idxs of the winner and check if there are insertions/deletions. For large insertions, check if there is inserted proteins.
        DEL_short = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
        DEL_large = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
        INS_short = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
        INS_large = [] # for insertions where the inserted sequence was not mapped to a protein, array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
        INS_large_identified = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx,'called_from':diamond_idx2,'insertion_data':<data>}
        for diamond_idx in organism_winner_data['diamond_idxs']:
            # get diamond entry
            diamond_entry = diamond_idx_hits[diamond_idx]
            #/
            # get rseq/qseq
            rseq = diamond_entry['rseq']
            qseq = diamond_entry['qseq']
            #/
            # get insertions in this alignment
            ins_ranges = get_seq2_content_ranges_in_seq1_gaps(rseq,qseq,msa_base_coord=diamond_entry['qcoords'][0],seq1_base_coord=diamond_entry['qcoords'][0],seq2_base_coord=diamond_entry['rcoords'][0])
            #/
            # get deletions in this alignment
            del_ranges = get_seq2_content_ranges_in_seq1_gaps(qseq,rseq,msa_base_coord=diamond_entry['rcoords'][0],seq1_base_coord=diamond_entry['rcoords'][0],seq2_base_coord=diamond_entry['qcoords'][0])
            #/
            ## Group deletions as "small" or "large"
            large_dels = []
            short_dels = []
            for del_range in del_ranges:
                if del_range[-1] - del_range[0] >= large_INS_DEL_threshold:
                    large_dels.append(del_range)
                else:
                    short_dels.append(del_range)
            ##/
            ## Check insertions, group as "small" or "large. For large insertions, check if there is diamond mappings that match the insertion coordinates
            # sort inses
            large_inses = []
            short_inses = []
            for ins_range in ins_ranges:
                if ins_range[-1] - ins_range[0] >= large_INS_DEL_threshold:
                    large_inses.append(ins_range)
                else:
                    short_inses.append(ins_range)
            #/
            # check large inses for inserted sequence match to protein
            ins_protein_completeness_threshold_frac = 0.7 # ignore proteins that are too large to be inserted fully (i.e. if set to 0.7, it will consider all proteins that can fit with >70% of their sequence)
            ins_ranges_insertions = {} # ins_range enum -> best candidate insertion
            for ins_range_enum,ins_range in enumerate(large_inses):
                # find candidates for insertion
                best_insertion_candidate = None # try to find the best candidate, scored as the candidate which spans most numBP of the INS
                best_insertion_candidate_ident = None
                for diamond_idx2 in ctg_diamond_idxs.get(diamond_entry['qname'],set()):
                    diamond_entry2 = diamond_idx_hits[diamond_idx2]
                    # skip the diamond_entry2 if the inserted size deviates too much from the protein size
                    diamond_entry2_swissprot = swissprot_data[diamond_entry2['sID']]
                    diamond_entry2_rlen = diamond_entry2_swissprot['sequence_length']*3 # convert amino acid length to nucleotide length
                    if diamond_entry2_rlen < (ins_range[-1]-ins_range[0])*ins_protein_completeness_threshold_frac: continue
                    #/
                    # get numBP ovlp of the tested diamond_entry2 to the insertion. Negative numbers indicate that these entries do not overlap
                    ins_candidate_numBP_ovlp = global_functions.getRangeOvlp([ins_range[1]['seq1_start'],ins_range[1]['seq1_end']],diamond_entry2['qcoords'])
                    #/
                    # skip the diamond_entry2 if it did not overlap the inserted region on the query
                    if ins_candidate_numBP_ovlp < 0: continue
                    #/
                    # get the perc_ident of diamond_entry2 within the ins range
                    diamond_entry2_ins_numBP_match = 0
                    for MSA_pos,(rnucl,qnucl) in enumerate(zip(diamond_entry2['rseq'],diamond_entry2['qseq'])):
                        # get coordinate of MSA to check
                        qpos = diamond_entry2['qcoords'][0] + MSA_pos*3 # multiply by 3 to account pos for amino acids in the qseq/rseq
                        #/
                        # skip if qcoord does not overlap the inserted sequence
                        if not (qpos >= ins_range[0] and qpos <= ins_range[-1]): continue
                        #/
                        # only count matches (skip gaps, skip mismatches)
                        if rnucl != '-' and rnucl == qnucl:
                            diamond_entry2_ins_numBP_match += 3 # add 3 for each match since we compare amino acids but do other stuff with nucleotides
                        #/
                    
                    diamond_entry2_ins_ident = diamond_entry2_ins_numBP_match / (ins_range[-1]-ins_range[0]) # compute identity as the whole INS-range should match
                    #/
                    # check if this diamond_entry2 was better than a previous candidate
                    if best_insertion_candidate_ident == None or diamond_entry2_ins_ident > best_insertion_candidate_ident:
                        best_insertion_candidate = diamond_entry2
                        best_insertion_candidate_ident = diamond_entry2_ins_ident*100 # save ident as percentage
                    #/
                #/
                # save to outer
                if best_insertion_candidate:
                    ins_ranges_insertions[ins_range_enum] = {'winner':best_insertion_candidate,'ident':best_insertion_candidate_ident}
                #/
            #/
            ##/
            ## Save to outer
            # save short deletions
            for del_range  in short_dels:
                tmp_save = {'rcoords':del_range,'len':del_range[1]['seq2_end']-del_range[1]['seq2_start']+1,'called_within':diamond_idx}
                DEL_short.append(tmp_save)
            #/
            # save large deletions
            for del_range  in large_dels:
                tmp_save = {'rcoords':del_range,'len':del_range[1]['seq2_end']-del_range[1]['seq2_start']+1,'called_within':diamond_idx}
                DEL_large.append(tmp_save)
            #/
            # save short insertions
            for short_ins in short_inses:
                tmp_save = {'qcoords':short_ins,'len':short_ins[1]['seq1_end']-short_ins[1]['seq1_start']+1,'called_within':diamond_idx}
                INS_short.append(tmp_save)
            #/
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
            ##/
        ##/
        ## Save to outer
        assignment_data['INS_short'] += INS_short
        assignment_data['DEL_short'] += DEL_short
        assignment_data['DEL_large'] += DEL_large
        assignment_data['INS_large'] += INS_large
        assignment_data['INS_large_identified'] += INS_large_identified
        ##/
        ## Save some INFO
        for enum,INS in enumerate(DEL_short):
            INFO_small_dels_called.append(ctg+'||'+str(enum))
        for enum,INS in enumerate(DEL_large):
            INFO_large_dels_called.append(ctg+'||'+str(enum))
        for enum,INS in enumerate(INS_short):
            INFO_small_ins_called.append(ctg+'||'+str(enum))
        for enum,INS in enumerate(INS_large):
            INFO_large_ins_called.append(ctg+'||'+str(enum))
        for enum,INS in enumerate(INS_large_identified):
            INFO_large_ins_called_identified.append(ctg+'||'+str(enum))
        ##/
    ##/

## Print large identified insertions
print('########## LARGE INSES FOUND AND IDENTIFIED:')
for ctg,assignment_data in ctgs_organisms_assignments_data.items():
    # skip ctg if it did not have LARGE ins that was identified
    CK = 'INS_large_identified'
    if not CK in assignment_data: continue
    INS_large_identified = assignment_data['INS_large_identified']
    if not INS_large_identified: continue
    #/
    
    # print found INSes
    for INS in INS_large_identified:
        print(f"ctg={ctg}\t name={INS['insertion']}\t start,end={INS['qcoords'][0]},{INS['qcoords'][-1]}\t foreign_organism={INS['insertion_data']['organism']}\t ident={INS['insertion_data']['perc_ident']}")
print('###########################################')
##/

# Print some stats
if 1 and 'IDE-print':
    print('Number of calls:')
    print('Short deletions:                         '+str(len(INFO_small_dels_called)))
    print('Large deletions:                         '+str(len(INFO_large_dels_called)))
    print('Short insertions:                        '+str(len(INFO_small_ins_called)))
    print('Large insertions:                        '+str(len(INFO_large_ins_called)))
    print('Large insertions (identified sequence):  '+str(len(INFO_large_ins_called_identified)))
#/
###/

##### Functions to get family/genus from a taxid (single) or taxids (dict/array)
def get_family_genus_from_taxids_input(input_taxids,return_dict_keys=False,input_is_single=False):
    #
    # Input: a list/set/dict of taxids. If a dictionary is supplied with "return_dict_keys" then the output will have the "value" from the input output in the return as "value"
    # Return: families/genuses of the input
    #
    
    # check if user input a single taxid, then convert it into a single-entry list for code to parse
    if input_is_single:
        input_taxids = [input_taxids]
    #/
    
    # get families/genuses at input
    families_found = {}
    genuses_found = {}
    for taxid in input_taxids:
        organism = taxid2organism[taxid]
        lineage = taxids_sID_entry[taxid]['organism_classification']
        if len(lineage) < 1: lineage = ['no_fam','no_genus']
        if len(lineage) < 2: lineage.append('no_genus')
        genus = lineage[-1]
        family = lineage[-2]
        
        # check if this key (taxid) has a value (e.g. source) to save
        value = None
        if type(input_taxids) == dict and return_dict_keys:
            value = '||'.join(input_taxids[taxid])
        #/
        
        global_functions.init(families_found,family,set())
        global_functions.init(genuses_found,genus,set())
        families_found[family].add(value)
        genuses_found[genus].add(value)
    #/
    # check if the return should not be a dict
    if not return_dict_keys:
        families_found = set(families_found)
        genuses_found = set(genuses_found)
    #/
    # check if user input a single taxid, then return a single output
    if input_is_single:
        families_found = list(families_found)[0]
        genuses_found = list(genuses_found)[0]
    #/
    # return
    return families_found,genuses_found
    #/

def get_taxids_from_ctgs_and_insertions(contigs_to_include,parse_contigs=True,parse_insertions=True):
    taxids_found = {} # taxid -> "source" [contig or INS]
    # get taxids from ctg "winners" and "INS_large_identified"
    for ctg,assignment_data in ctgs_organisms_assignments_data.items():
        # skip contig if not part of input "contigs_to_include"
        if not ctg in contigs_to_include: continue
        #/
        # get winner taxids
        if parse_contigs:
            for taxid in assignment_data['winners']:
                global_functions.init(taxids_found,taxid,set())
                taxids_found[taxid].add('ctg')
        #/
        # get taxids from insertion calls
        if parse_insertions:
            checkKey = 'INS_large_identified'
            if checkKey in assignment_data and assignment_data[checkKey]:
                for INS in assignment_data[checkKey]:
                    ins_taxid_source = INS['insertion_data']['taxid']
                    global_functions.init(taxids_found,ins_taxid_source,set())
                    taxids_found[ins_taxid_source].add('ins')
        #/
    #/
    # return
    return taxids_found
    #/
#####/

### 2 (given an input-set of "winners data" [i.e. input a contig, or merge the output of "all/multiple" contigs] check if there is unexpected combinations of organisms)
if 0 and 'IDE':
    
    ## get organisms at full dataset
    # get taxids from all contigs winners + insertions to the contigs
    taxids_to_scan = get_taxids_from_ctgs_and_insertions(list(ctgs_organisms_assignments_data),parse_contigs=True,parse_insertions=True)
    #/
    # get family/genuses
    full_dataset_families_found,full_dataset_genuses_found = get_family_genus_from_taxids_input(taxids_to_scan,return_dict_keys=True)
    #/
    ##/
    
    ## IDE-print numBP mapped per winner
    if 0:
        for taxid_to_scan in sorted(taxids_to_scan,key=lambda x: sum(taxids_numBP_mapped_per_ctg[x].values())):
            print(taxid2organism[taxid_to_scan], taxids_numBP_mapped_per_ctg[taxid_to_scan])
    ##/
    ## IDE-print numBP of uniqRanges per winner
    if 1:
        # get numBP at uniqranges (note: this does not count INSes)
        taxids_uniqRanges_numBP = {} # taxid -> numBP at uniqRanges
        taxids_uniqRanges_qnames = {} # taxid -> qnames at uniqRanges
        family_uniqRanges_numBP = {} # family -> numBP
        family_uniqRanges_qnames = {} # family -> qnames
        genus_uniqRanges_numBP = {} # genus -> numBP
        genus_uniqRanges_qnames = {} # genus -> qnames
        for ctg,assignment_data in ctgs_organisms_assignments_data.items():
            for taxid,winner_data in assignment_data['winners_data'].items():
                for rangee in winner_data['ranges'][ctg]:
                    numBP = rangee[-1]-rangee[0]
                    
                    organism = taxid2organism[taxid]
                    lineage = taxids_sID_entry[taxid]['organism_classification']
                    genus = lineage[-1]
                    family = lineage[-2]
                    
                    # save at taxid
                    global_functions.init(taxids_uniqRanges_numBP,taxid,0)
                    taxids_uniqRanges_numBP[taxid] += numBP
                    global_functions.init(taxids_uniqRanges_qnames,taxid,set())
                    taxids_uniqRanges_qnames[taxid].add(ctg)
                    #/
                    # save at family
                    global_functions.init(family_uniqRanges_numBP,family,0)
                    family_uniqRanges_numBP[family] += numBP
                    global_functions.init(family_uniqRanges_qnames,family,set())
                    family_uniqRanges_qnames[family].add(ctg)
                    #/
                    # save at genus
                    global_functions.init(genus_uniqRanges_numBP,genus,0)
                    genus_uniqRanges_numBP[genus] += numBP
                    global_functions.init(genus_uniqRanges_qnames,genus,set())
                    genus_uniqRanges_qnames[genus].add(ctg)
                    #/
        #/
        # print
        if 0 and 'print per taxid':
            for taxid,numBP in sorted(taxids_uniqRanges_numBP.items(),key=lambda x: x[1]):
                organism = taxid2organism[taxid]
                print(organism,numBP,len(taxids_uniqRanges_qnames[taxid]))
        if 1 and 'print per family':
            print('FAMILY:')
            for family,numBP in sorted(family_uniqRanges_numBP.items(),key=lambda x: x[1]):
                print(family,numBP,len(family_uniqRanges_qnames[family]))
            
        if 1 and 'print per genus':
            print('GENUS:')
            for genus,numBP in sorted(genus_uniqRanges_numBP.items(),key=lambda x: x[1]):
                print(genus,numBP,len(genus_uniqRanges_qnames[genus]))
        
        print(diamond_file_path)
        #/
    ##/
    
    ## get organisms per contig
    ctgs_organisms_summary = {} # ctg -> has_conflict [bool]
    for ctg,assignment_data in ctgs_organisms_assignments_data.items():
        # Get families/genuses at ctg
        taxids_to_scan = get_taxids_from_ctgs_and_insertions( [ctg] ,parse_contigs=True,parse_insertions=True)
        ctg_families_found,ctg_genuses_found = get_family_genus_from_taxids_input(taxids_to_scan,return_dict_keys=True)
        #/
        # save
        ctgs_organisms_summary[ctg] = {'family':ctg_families_found,'genus':ctg_genuses_found}
        #/
    ##/
    ## get contigs per organism
    for ctg,lineage_classis in ctgs_organisms_assignments_data.items():
        pass
    ##/
###/

### Write output
# init outdir
if not os.path.exists(output_path):         os.makedirs(output_path)

## Write summary
with open(output_path+'/'+output_basename+'.calls_overview.tsv','w') as nf:
    writeArr = []
    writeArr.append('Number of calls:')
    writeArr.append('Short deletions:\t'+str(len(INFO_small_dels_called)))
    writeArr.append('Large deletions:\t'+str(len(INFO_large_dels_called)))
    writeArr.append('Short insertions:\t'+str(len(INFO_small_ins_called)))
    writeArr.append('Large insertions:\t'+str(len(INFO_large_ins_called)))
    writeArr.append('Large insertions (identified sequence):\t'+str(len(INFO_large_ins_called_identified)))
    
    nf.write('\n'.join(map(str,writeArr))+'\n')
##/

## Write something like.... Write output per contig per row:    winner organism, winner family, genus, lineage, number of uniqRanges, number of basepairs in uniq numBP, number of basepairs under swissprot hits (diamond idxs), number of swissprots hit (diamond idxs)
with (open(output_path+'/'+output_basename+'.query.tsv','w') as nf_ctg,
      open(output_path+'/'+output_basename+'.ins.tsv','w') as nf_ins,
      open(output_path+'/'+output_basename+'.query_conflicts.tsv','w') as nf_conflict):
    
    # write headers
    header = ['query','family','genus','lineage','name','taxid','assignment_iteration','numBP','numBP_uniq','num_uniq_ranges','num_targets','identity_global_median','identity_global_min','identity_global_max']
    nf_ctg.write('\t'.join(map(str,header))+'\n')
    
    header = ['ins_name','ins_site','ins_loci_name','ins_loci_coordinates',
              'ins_family','ins_genus','ins_lineage','ins_name','ins_taxid',
              'target_family','target_genus','target_lineage','target_name','target_taxid','foreign_insertion',
              'identity_global','alen_AA','alen_nucl',
              'insertion_gc','host_gc','gc_deviation']
    
    nf_ins.write('\t'.join(map(str,header))+'\n')
    
    header = ['ctg','families_numBPs_uniq','genuses_numBPs_uniq','families_uniqRanges','genuses_uniqRanges']
    nf_conflict.write('\t'.join(map(str,header))+'\n')
    #/
    # write data
    for ctg,assignment_data in ctgs_organisms_assignments_data.items():
        # write taxid ctg winners
        families_numBPs_uniq = {} # keep track of which genuses/families were written for contig. If multiple families then write it in separate file
        genuses_numBPs_uniq = {}
        families_numBPs_uniqRanges = {} # keep track of which genuses/families were written for contig. If multiple families then write it in separate file
        genuses_numBPs_uniqRanges = {}
        for taxid,winner_data in assignment_data['winners_data'].items():
            # get which iteration this taxid was a winner
            assigned_in_iteration = assignment_data['winners'][taxid]
            #/
            # get winner genus/family
            taxid_name = taxid2organism[taxid]
            family,genus = get_family_genus_from_taxids_input( taxid, input_is_single=True )
            #/
            # get lineage
            lineage = lineages_data[genus]
            #/
            # count number of BPs [all mapped and uniqranges], uniqranges, number of swissprots hits, identities of hits
            num_targets = len(winner_data['diamond_idxs'])
            numBP = 0
            idents = []
            for diamond_idx in winner_data['diamond_idxs']:
                diamond_entry = diamond_idx_hits[diamond_idx]
                numBP += diamond_entry['qcoords'][-1]-diamond_entry['qcoords'][0]
                idents.append(diamond_entry[identity_key_to_use])
            #idents_sorted = sorted(idents,reverse=True)
            idents_median = round(median(idents),2)
            idents_min = round(min(idents),2)
            idents_max = round(max(idents),2)
            
            num_uniqRanges = len(winner_data['ranges'][ctg])
            numBP_uniqRanges = 0
            for uniqRange in winner_data['ranges'][ctg]:
                numBP_uniqRanges += uniqRange[-1]-uniqRange[0]
            #/
            # compile writeArr and write
            writeArr = [ ctg,family,genus,lineage,taxid_name,taxid,assigned_in_iteration,numBP,numBP_uniqRanges,num_uniqRanges,num_targets,idents_median,idents_min,idents_max ]
            nf_ctg.write('\t'.join(map(str,writeArr))+'\n')
            #/
            # save numBP/uniqRanges per genus/family
            global_functions.init(families_numBPs_uniq,family,0)
            families_numBPs_uniq[family] += numBP_uniqRanges
            global_functions.init(families_numBPs_uniqRanges,family,[])
            families_numBPs_uniqRanges[family] += sorted(winner_data['ranges'][ctg],key=lambda x: x[0])
            
            global_functions.init(genuses_numBPs_uniq,genus,0)
            genuses_numBPs_uniq[genus] += numBP_uniqRanges
            global_functions.init(genuses_numBPs_uniqRanges,genus,[])
            genuses_numBPs_uniqRanges[genus] += sorted(winner_data['ranges'][ctg],key=lambda x: x[0])
            #/
        #/
        # check if there was organism-conflicts on ctg, and if so then write
        if len(genuses_numBPs_uniq) > 1 or len(families_numBPs_uniq) > 1:
            # format family
            family_numBP_arr = []
            family_ranges_arr = []
            for family,numBPs_uniq in sorted(families_numBPs_uniq.items(),key=lambda x: x[1], reverse=True):
                family_numBP_arr.append(family+': '+str(numBPs_uniq))
                family_ranges_arr.append(family+': '+str(';'.join(['-'.join(map(str,uniqRange)) for uniqRange in families_numBPs_uniqRanges[family]])))
            #/
            # format genus
            genus_numBP_arr = []
            genus_ranges_arr = []
            for genus,numBPs_uniq in sorted(genuses_numBPs_uniq.items(),key=lambda x: x[1], reverse=True):
                genus_numBP_arr.append(genus+': '+str(numBPs_uniq))
                genus_ranges_arr.append(genus+': '+str(';'.join(['-'.join(map(str,uniqRange)) for uniqRange in genuses_numBPs_uniqRanges[genus]])))
            #/
            # compile writeArr and write
            writeArr = [ctg]
            
            writeArr.append(', '.join(family_numBP_arr))
            writeArr.append(', '.join(genus_numBP_arr))
            
            writeArr.append(', '.join(family_ranges_arr))
            writeArr.append(', '.join(genus_ranges_arr))
            
            nf_conflict.write('\t'.join(map(str,writeArr))+'\n')
            #/
        #/
        # write insertions
        if 'INS_large_identified' in assignment_data and assignment_data['INS_large_identified']:
            for INS in assignment_data['INS_large_identified']:
                #
                called_within = INS['called_within']
                called_within_entry = diamond_idx_hits[called_within]
                called_from = INS['called_from']
                called_from_entry = diamond_idx_hits[called_from]
                insertion_name = INS['insertion']
                insertion_site_name = called_within_entry['sID']
                ins_taxid = called_from_entry['taxid']
                ins_taxid_name = taxid2organism[ins_taxid]
                target_taxid = called_within_entry['taxid']
                target_taxid_name = taxid2organism[target_taxid]
                #/
                # get INS genus/family/lineage
                ins_family,ins_genus = get_family_genus_from_taxids_input( called_from_entry['taxid'], input_is_single=True )
                ins_lineage = lineages_data[ins_genus]
                #/
                # get target genus/family/lineage
                target_family,target_genus = get_family_genus_from_taxids_input( called_within_entry['taxid'], input_is_single=True )
                target_lineage = lineages_data[target_genus]
                #/
                # add a check if insertion and target have same family ("foreign insertion")
                ins_and_target_different_family = False
                if ins_family != target_family:
                    ins_and_target_different_family = True
                #/
                #
                qname = INS['insertion_data']['qname'] # query name of insertion loci
                qcoords = INS['insertion_data']['qcoords'] # coordinates of insertion loci
                qcoords_format = '-'.join(map(str,qcoords))
                ident = round(INS['insertion_data'][identity_key_to_use],2)
                alen_AA = INS['insertion_data']['alen']
                alen_nucl = alen_AA*3
                #/
                # compile writeArr and write
                ins_gc = INS.get('insertion_gc','')
                host_gc = INS.get('host_gc','')
                gc_dev = INS.get('gc_deviation','')
                writeArr = [ insertion_name,insertion_site_name,qname,qcoords_format,
                            ins_family,ins_genus,ins_lineage,ins_taxid_name,ins_taxid,
                            target_family,target_genus,target_lineage,target_taxid_name,target_taxid,
                            ins_and_target_different_family,ident,alen_AA,alen_nucl,
                            ins_gc,host_gc,gc_dev ]
                
                nf_ins.write('\t'.join(map(str,writeArr))+'\n')
                #/
        #/
    #/
##/

## Write calls (excluding "large INSes with identified sequence", will handle separately)
with open(output_path+'/'+output_basename+'.calls.tsv','w') as nf:
    # header
    header = ['type','qcoords','len','internal_feature','external_feature']
    nf.write('\t'.join(map(str,header))+'\n')
    #/
    # write data
    for ctg,assignment_data in ctgs_organisms_assignments_data.items():
        # fetch SV calls (if they exist)
        calls_fetched = {}
        keys_to_get = ['INS_short','INS_large','DEL_short','DEL_large']
        for key_to_get in keys_to_get:
            if key_to_get in assignment_data:
                calls_fetched[key_to_get] = assignment_data[key_to_get]
            else:
                calls_fetched[key_to_get] = []
        #/
        # join calls as arr (will sort by qcoord in output)
        calls_arr = []
        for call_type,calls in calls_fetched.items():
            calls_arr.append([])
            
        #/
    #/
##/
###/