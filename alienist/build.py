#!/usr/bin/env python3

import argparse
import os
import sys
import shutil
import subprocess
import logging

from alienist import cli_args
from alienist import global_functions


software_description = '''
                        Compiles a Diamond sequence database (*.dmnd) from UniProt sequence file (*.fasta.gz, see https://www.uniprot.org/help/downloads)
                        Wraps Diamond makedb
                        '''

log = logging.getLogger('alienist.build')


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    ### Parse input arguments
    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i','--input',required=True,help='Path to UniProt sequence file (e.g. Swissprot: uniprot_sprot.fasta.gz')
    argparser.add_argument('-o','--output',required=True,help='Path to output Diamond database (e.g. uniprot.dmnd)')
    argparser.add_argument('-t','--threads',required=False,default=None,type=cli_args.positive_int,help='Threads for diamond makedb (default: DIAMOND default)')
    args = argparser.parse_args(argv)

    uniprot_sequence_file_path = args.input
    diamond_output_path = args.output

    ## validate
    if not os.path.exists(uniprot_sequence_file_path):
        log.error(f'Could not locate sequence file at path: {uniprot_sequence_file_path}')
        return 1
    if shutil.which('diamond') is None:
        log.error('DIAMOND not found on PATH. Install it (e.g. `mamba install -c bioconda diamond`) '
                  'and ensure `diamond` is callable.')
        return 1

    problem = global_functions.check_gzip_complete(uniprot_sequence_file_path)
    if problem:
        log.error(problem)
        return 1

    ### Execute diamond makedb
    os.makedirs(os.path.dirname(os.path.abspath(diamond_output_path)), exist_ok=True)
    cmd_makedb = ['diamond',
                  'makedb',
                  '--in',uniprot_sequence_file_path,
                  '--db',diamond_output_path]
    if args.threads is not None:
        cmd_makedb += ['--threads',str(args.threads)]
    completed = subprocess.run(cmd_makedb)
    if completed.returncode != 0:
        log.error(f'diamond makedb failed (exit code {completed.returncode}). Attempted command: {cmd_makedb}')
        return completed.returncode

    ### Validate. DIAMOND appends '.dmnd' when the given output path lacks the
    ### suffix, so accept either form rather than reporting a false failure.
    built_path = global_functions.resolve_dmnd_path(diamond_output_path)
    if built_path is None or os.path.getsize(built_path) == 0:
        log.error('Could not locate output diamond database, it seems that the database build was not successful')
        log.error(f'Attempted command: {cmd_makedb}')
        return 1
    log.info(f'Built DIAMOND database: {built_path}')

    return 0


if __name__ == '__main__':
    sys.exit(main())