#!/usr/bin/env python3

import argparse
import os
import sys
import subprocess
import logging


software_description = '''
                        Compiles a metadata database (*.sql) from UniProt data file (*.dat.gz, see https://www.uniprot.org/help/downloads) to increase performance
                        '''

log = logging.getLogger('alienist.metadata')


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    ### Parse input arguments
    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i','--input',required=True,help='Path to UniProt data file (e.g. Swissprot: uniprot_sprot.dat.gz)')
    argparser.add_argument('-o','--output',required=True,help='Path to output UniProt metadata database (e.g. uniprot.sql)')
    args = argparser.parse_args(argv)

    uniprot_data_file_path = args.input
    metadata_output_path = args.output

    ## validate
    if not os.path.exists(uniprot_data_file_path):
        log.error(f'Could not locate UniProt data file at path: {uniprot_data_file_path}')
        return 1
    ##/

    ### Execute uniprot_to_sqlite as a module (works for both installed package and source checkout)
    cmd_uniprot_to_sqlite = [sys.executable, '-m', 'alienist.uniprot_to_sqlite',
                             '--input',uniprot_data_file_path,
                             '--output',metadata_output_path,
                             '--keys_to_parse','entry_name,taxonomy_id,organism,organism_classification,sequence_length,description'] # keys to extract from uniprot db into the SQLite database (description carries the protein name, used for mobility-element corroboration)
    completed = subprocess.run(cmd_uniprot_to_sqlite)
    if completed.returncode != 0:
        log.error(f'uniprot_to_sqlite failed (exit code {completed.returncode}). Attempted command: {cmd_uniprot_to_sqlite}')
        return completed.returncode
    ###/

    ### Validate
    if not (os.path.exists(metadata_output_path) and os.path.getsize(metadata_output_path) > 0):
        log.error('Could not locate output sql database, it seems that the database build was not successful')
        log.error(f'Attempted command: {cmd_uniprot_to_sqlite}')
        return 1
    ###/

    return 0


if __name__ == '__main__':
    sys.exit(main())