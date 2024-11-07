#!/usr/bin/env python3

import argparse
import os
import sys
import subprocess


##### INPUTS
software_description = '''
                        Compiles a metadata database (*.sql) from UniProt data file (*.dat.gz, see https://www.uniprot.org/help/downloads) to increase performance
                        '''

### Parse input arguments
## setup
argparser = argparse.ArgumentParser(description=software_description)

argparser.add_argument('-i','--input',required=True,help='Path to UniProt data file (e.g. Swissprot: uniprot_sprot.dat.gz)')
argparser.add_argument('-o','--output',required=True,help='Path to output UniProt metadata database (e.g. uniprot.sql)')
##/
## parse input
args = argparser.parse_args()

uniprot_data_file_path = args.input
metadata_output_path = args.output
##/
## validate
if not os.path.exists(uniprot_data_file_path):
    print(f'Could not locate UniProt data file at path: {uniprot_data_file_path}')
    print('Terminating!')
    sys.exit()
##/
###/

### Execute uniprot_to_sqlite cmd
cmd_uniprot_to_sqlite = ['uniprot_to_sqlite.py',
                         '--input',uniprot_data_file_path,
                         '--output',metadata_output_path,
                         '--keys_to_parse','entry_name,taxonomy_id,organism,organism_classification,sequence_length'] # keys to extract from uniprot db into the SQLite database
subprocess.call(' '.join(cmd_uniprot_to_sqlite),shell=True)
###/

### Validate
if not (os.path.exists(metadata_output_path) and os.path.getsize(metadata_output_path) > 0):
    print('WARNING: Could not locate output sql database, it seems that the database build was not successful')
    print('Attempted command:')
    print(f'{cmd_uniprot_to_sqlite}')
    print('Terminating!')
    sys.exit()
###/