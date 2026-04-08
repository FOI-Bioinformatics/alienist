#!/usr/bin/env python3

import argparse
import os
import sys
import subprocess


##### INPUTS
software_description = '''
                        Align input query to a built Diamond database
                        Wraps Diamond blastx
                        '''

### Parse input arguments
## setup
argparser = argparse.ArgumentParser(description=software_description)

argparser.add_argument('-q','--query',required=True,help='Path to query file')
argparser.add_argument('-d','-db','--database','--db',required=True,help='Path to Diamond database')
argparser.add_argument('-o','--output',required=True,help='Path to output alignment file')
argparser.add_argument('-t','--threads',required=False,default=None,type=int,help='Threads to pass to Diamond aligner')
argparser.add_argument('--sensitivity',required=False,default='sensitive',choices=('fast','default','mid-sensitive','sensitive','more-sensitive','very-sensitive','ultra-sensitive'),help='DIAMOND sensitivity mode (default: "sensitive")')
argparser.add_argument('--evalue',required=False,default=1e-5,type=float,help='E-value threshold for DIAMOND (default: 1e-5)')
argparser.add_argument('--max_target_seqs',required=False,default=25,type=int,help='Maximum number of target sequences per query to report. Set to 0 for exhaustive search (default: 25)')
##/

## parse input
args = argparser.parse_args()

query_file_path = args.query
diamond_database_file_path = args.database
alignment_output_path = args.output
threads_to_use = args.threads
sensitivity_mode = args.sensitivity
evalue_threshold = args.evalue
max_target_seqs = args.max_target_seqs
if max_target_seqs == 0:
    max_target_seqs = 999999999
##/
## validate
if not os.path.exists(query_file_path):
    print(f'Could not locate query file at path: {query_file_path}')
    print('Terminating!')
    sys.exit()
if not os.path.exists(diamond_database_file_path):
    print(f'Could not locate Diamond database file at path: {diamond_database_file_path}')
    print('Terminating!')
    sys.exit()
##/
###/

### Execute uniprot_to_sqlite cmd
cmd_diamond_blastx = ['diamond',
                      'blastx',
                      '--query',query_file_path,
                      '--db',diamond_database_file_path,
                      '--out',alignment_output_path,
                      '--max-target-seqs',str(max_target_seqs),
                      '--evalue',str(evalue_threshold),
                      '--outfmt','6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped']

# add sensitivity mode (skip if 'default' to use DIAMOND's built-in default, or 'fast' which is the same)
if sensitivity_mode not in ('default','fast'):
    cmd_diamond_blastx += ['--'+sensitivity_mode]
#/
# if specified, add threads
if threads_to_use != None:      cmd_diamond_blastx += ['--threads',threads_to_use]
#/

subprocess.call(' '.join(map(str,cmd_diamond_blastx)),shell=True)
###/

### Validate
if not (os.path.exists(alignment_output_path) and os.path.getsize(alignment_output_path) > 0):
    print('WARNING: Could not locate output alignment, it seems that diamond did not run successfully')
    print('Attempted command:')
    print(f'{alignment_output_path}')
    print('Terminating!')
    sys.exit()
###/