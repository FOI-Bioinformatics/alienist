#!/usr/bin/env python3
"""Build a reduced "representative" DIAMOND database by clustering.

Searching a fast pass against the full database (e.g. all of UniProt TrEMBL) is
wasteful: many sequences are near-duplicates. Clustering collapses them to a set
of representatives, producing a much smaller database that the fast organism-
assignment pass of `alienist screen` can search far more quickly. The full database
is still used for the sensitive second pass, so detection sensitivity is retained.

Workflow:
  1. cluster the sequences with `diamond cluster` (or `diamond linclust`),
  2. read the representative (centroid) ids from the cluster table,
  3. extract those sequences from the source FASTA,
  4. build a representative DIAMOND database with `diamond makedb`.

Representative ids are matched against FASTA record ids (the header token before
the first space), which is the same id DIAMOND reports, so the resulting
database is a strict subset of the full one and needs no separate metadata.
"""

import argparse
import os
import sys
import subprocess
import logging
import tempfile
import shutil

from Bio import SeqIO

from alienist import cli_args
from alienist import global_functions

software_description = '''
                        Cluster a protein database into representative sequences and
                        build a reduced DIAMOND database for the fast pass of "screen".
                        '''

log = logging.getLogger('alienist.cluster')


def _read_representatives(clusters_tsv):
    """Representative ids are the unique values in column 1 of the cluster table."""
    reps = set()
    with open(clusters_tsv) as fo:
        for line in fo:
            fields = line.rstrip('\n').split('\t')
            if fields and fields[0]:
                reps.add(fields[0])
    return reps


def _extract_representative_fasta(source_fasta, representatives, out_fasta):
    """Write the representative records from the source FASTA. Returns count written."""
    written = 0
    with global_functions.open_maybe_gzip(source_fasta) as fin, open(out_fasta, 'w') as fout:
        for record in SeqIO.parse(fin, 'fasta'):
            if record.id in representatives:
                fout.write(f'>{record.description}\n{str(record.seq)}\n')
                written += 1
    return written


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-i', '--input', required=True, help='Path to the source protein FASTA (e.g. uniprot_trembl.fasta.gz)')
    argparser.add_argument('-o', '--output', required=True, help='Path to the output representative DIAMOND database (e.g. trembl_rep.dmnd)')
    argparser.add_argument('--db', required=False, default=None, help='Path to a pre-built full DIAMOND database to cluster. If omitted, one is built from --input (default: build from input)')
    argparser.add_argument('--approx_id', required=False, default=50.0, type=cli_args.percent, help='Clustering identity threshold percent. Lower = smaller database, less specific representatives (default: 50)')
    argparser.add_argument('--method', required=False, default='cluster', choices=('cluster', 'linclust'), help='DIAMOND clustering method. "linclust" is linear-time and faster for very large databases (default: "cluster")')
    argparser.add_argument('--memory_limit', required=False, default=None, help='DIAMOND memory limit (-M, e.g. "16G"). Default: DIAMOND default')
    argparser.add_argument('-t', '--threads', required=False, default=None, type=cli_args.positive_int, help='Threads for DIAMOND (default: all cores)')
    argparser.add_argument('--keep_intermediate', required=False, default=False, action='store_true', help='Keep the cluster table and representative FASTA (default: remove)')
    args = argparser.parse_args(argv)

    if not os.path.exists(args.input):
        log.error(f'Could not locate input FASTA at path: {args.input}')
        return 1
    if args.db is not None and not os.path.exists(args.db):
        # a typo'd --db must not silently fall through to a full (and potentially
        # very expensive) database rebuild from the input FASTA
        log.error(f'Could not locate DIAMOND database at path: {args.db}')
        return 1
    if shutil.which('diamond') is None:
        log.error('DIAMOND not found on PATH. Install it (e.g. `mamba install -c bioconda diamond`) '
                  'and ensure `diamond` is callable.')
        return 1
    # the cluster/linclust subcommands and --approx-id need DIAMOND >= 2.1.9;
    # an older binary fails with a cryptic unknown-subcommand error
    try:
        version_out = subprocess.run(['diamond', 'version'], capture_output=True, text=True)
        version_str = (version_out.stdout or '').strip().split()[-1]
        version_tuple = tuple(int(x) for x in version_str.split('.')[:3])
        if version_tuple < (2, 1, 9):
            log.error(f'DIAMOND {version_str} found, but `alienist cluster` needs the '
                      'cluster/linclust subcommands introduced in DIAMOND 2.1.9')
            return 1
    except (OSError, ValueError, IndexError):
        pass  # unparseable version output: proceed and let DIAMOND report

    threads = args.threads if args.threads is not None else os.cpu_count()

    workdir = tempfile.mkdtemp(prefix='alienist_cluster_')
    cluster_table = os.path.join(workdir, 'clusters.tsv')
    rep_fasta = os.path.join(workdir, 'representatives.faa')
    tmp_full_db = None

    try:
        ### Determine the full database to cluster
        if args.db is not None:
            full_db = args.db
        else:
            log.info('Building a temporary full DIAMOND database from the input FASTA')
            tmp_full_db = os.path.join(workdir, 'full.dmnd')
            rc = subprocess.run(['diamond', 'makedb', '--in', args.input, '--db', tmp_full_db,
                                 '--threads', str(threads)]).returncode
            if rc != 0:
                log.error('diamond makedb (temporary full database) failed')
                return rc
            full_db = tmp_full_db

        ### Cluster
        log.info(f'Clustering with diamond {args.method} (approx-id={args.approx_id})')
        cmd_cluster = ['diamond', args.method, '-d', full_db, '-o', cluster_table,
                       '--approx-id', str(args.approx_id), '--threads', str(threads)]
        if args.memory_limit is not None:
            cmd_cluster += ['-M', args.memory_limit]
        rc = subprocess.run(cmd_cluster).returncode
        if rc != 0:
            log.error(f'diamond {args.method} failed')
            return rc

        ### Extract representative sequences and build the reduced database
        representatives = _read_representatives(cluster_table)
        if not representatives:
            log.error('Clustering produced no representatives')
            return 1
        log.info(f'Found {len(representatives)} representative sequences; extracting from the source FASTA')
        written = _extract_representative_fasta(args.input, representatives, rep_fasta)
        if written != len(representatives):
            log.warning(f'Extracted {written} of {len(representatives)} representatives from the FASTA '
                        f'(ids may not match between the database and the FASTA headers)')
        if written == 0:
            log.error('No representative sequences could be extracted from the source FASTA')
            return 1

        log.info('Building the representative DIAMOND database')
        os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
        rc = subprocess.run(['diamond', 'makedb', '--in', rep_fasta, '--db', args.output,
                             '--threads', str(threads)]).returncode
        if rc != 0:
            log.error('diamond makedb (representative database) failed')
            return rc

        built = global_functions.resolve_dmnd_path(args.output)
        if built is None or os.path.getsize(built) == 0:
            log.error('Representative database was not produced')
            return 1

        log.info(f'Representative database written to {args.output} ({written} sequences)')
        return 0

    finally:
        if args.keep_intermediate:
            kept = os.path.join(os.path.dirname(os.path.abspath(args.output)) or '.', os.path.basename(args.output) + '.cluster_intermediate')
            # a leftover from a previous run would make shutil.move nest the new
            # workdir INSIDE the old directory instead of replacing it
            if os.path.exists(kept):
                shutil.rmtree(kept, ignore_errors=True)
            shutil.move(workdir, kept)
            log.info(f'Intermediate files kept in: {kept}')
        else:
            shutil.rmtree(workdir, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main())
