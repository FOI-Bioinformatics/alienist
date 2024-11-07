#!/usr/bin/env python3

import argparse
import os
import sys
import subprocess


##### INPUTS
software_description = '''
                        Compiles a Diamond sequence database (*.dmnd) from UniProt sequence file (*.fasta.gz, see https://www.uniprot.org/help/downloads)
                        Wraps Diamond makedb
                        '''

### Parse input arguments
## setup
argparser = argparse.ArgumentParser(description=software_description)

argparser.add_argument('-i','--input',required=True,help='Path to UniProt sequence file (e.g. Swissprot: uniprot_sprot.fasta.gz')
argparser.add_argument('-o','--output',required=True,help='Path to output Diamond database (e.g. uniprot.dmnd)')
##/
## parse input
args = argparser.parse_args()

uniprot_sequence_file_path = args.input
diamond_output_path = args.output
##/
## validate
if not os.path.exists(uniprot_sequence_file_path):
    print(f'Could not locate sequence file at path: {uniprot_sequence_file_path}')
    print('Terminating!')
    sys.exit()
##/
###/

### Execute diamond makedb
cmd_makedb = ['diamond',
              'makedb',
              '--in',uniprot_sequence_file_path,
              '--db',diamond_output_path]
subprocess.call(' '.join(cmd_makedb),shell=True)
###/

### Validate
if not (os.path.exists(diamond_output_path) and os.path.getsize(diamond_output_path) > 0):
    print('WARNING: Could not locate output diamond database, it seems that the database build was not successful')
    print('Attempted command:')
    print(f'{cmd_makedb}')
    print('Terminating!')
    sys.exit()
###/