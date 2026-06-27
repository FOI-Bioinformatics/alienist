#!/usr/bin/env python3

import sys
import os
import subprocess
import argparse
import time
import logging


submodules_available = ('build', 'metadata', 'uniref_metadata', 'cluster', 'align', 'parse', 'screen', 'report', 'calibrate', 'evaluate', 'classify',)
software_description = '''
                        ProPol:
                            ProPol (Protein Police) determines the organism of a sequence input, genome or contigs, and detects foreign insertions.
                        '''

log = logging.getLogger('propol')


def _check_duplicate_arguments(submodule_args):
    """Return a list of [arg, count] for option-like arguments supplied more than once."""
    args_count = {}
    for arg in submodule_args:
        args_count[arg] = args_count.get(arg, 0) + 1

    duplicates = []
    for arg, count in args_count.items():
        if (arg.startswith('-') or arg.startswith('--')) and count >= 2:
            duplicates.append([arg, count])
    return duplicates


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('submodule', choices=submodules_available, help='Submodule to run')
    argparser.add_argument('args', nargs=argparse.REMAINDER, help='Arguments to pass to the submodule')

    # Print help when invoked with no arguments
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        argparser.print_help(sys.stderr)
        return 0

    args = argparser.parse_args(argv)
    submodule = args.submodule
    submodule_args = args.args

    ## Validate: warn and stop if an option is supplied multiple times
    duplicates = _check_duplicate_arguments(submodule_args)
    if duplicates:
        log.error('Found arguments supplied multiple times:')
        for arg, count in duplicates:
            log.error(f'  {arg}\t{count}')
        log.error('Please specify each argument once. Terminating!')
        return 1
    ##/

    ## Dispatch to the submodule as a module (no shell, propagates failures)
    cmd = [sys.executable, '-m', 'propol.' + submodule] + submodule_args

    log.info(f'[TIMESTAMP][START] {time.strftime("%Y-%m-%d %H:%M:%S")}')
    time_start = time.time()
    completed = subprocess.run(cmd)
    time_end = time.time()
    log.info(f'[TIMESTAMP][END] {time.strftime("%Y-%m-%d %H:%M:%S")}')

    mins, secs = divmod(time_end - time_start, 60)
    hours, mins = divmod(mins, 60)
    log.info(f'[RUNTIME] Elapsed time: {int(hours):02d} hours and {int(mins):02d} minutes')

    if completed.returncode != 0:
        log.error(f'Submodule "{submodule}" failed with exit code {completed.returncode}')
    return completed.returncode
    ##/


if __name__ == '__main__':
    sys.exit(main())
