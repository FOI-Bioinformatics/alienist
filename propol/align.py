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
##/

## parse input
args = argparser.parse_args()

query_file_path = args.query
diamond_database_file_path = args.database
alignment_output_path = args.output
threads_to_use = args.threads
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
                      '--max-target-seqs','999999999',
                      '--outfmt','6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qstrand qseq_gapped sseq_gapped']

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