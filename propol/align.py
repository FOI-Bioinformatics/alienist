#!/usr/bin/env python3

import argparse
import os
import sys
import subprocess
import logging
import time


software_description = '''
                        Align input query to a built Diamond database
                        Wraps Diamond blastx
                        '''

log = logging.getLogger('propol.align')


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    ### Parse input arguments
    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-q','--query',required=True,help='Path to query file')
    argparser.add_argument('-d','-db','--database','--db',required=True,help='Path to Diamond database')
    argparser.add_argument('-o','--output',required=True,help='Path to output alignment file')
    argparser.add_argument('-t','--threads',required=False,default=None,type=int,help='Threads to pass to Diamond aligner (default: all available cores)')
    argparser.add_argument('--sensitivity',required=False,default='sensitive',choices=('fast','default','mid-sensitive','sensitive','more-sensitive','very-sensitive','ultra-sensitive'),help='DIAMOND sensitivity mode (default: "sensitive"). Lower sensitivity is much faster against large databases')
    argparser.add_argument('--evalue',required=False,default=1e-5,type=float,help='E-value threshold for DIAMOND (default: 1e-5)')
    argparser.add_argument('--max_target_seqs',required=False,default=0,type=int,help='Maximum target sequences reported PER QUERY SEQUENCE (per contig, not per gene). A whole-contig query has many genes, so a low value drops real hits; the default is 0 (exhaustive) for complete whole-genome results. For speed against large databases use the "screen" two-pass workflow or set a high value explicitly (default: 0 = exhaustive)')
    # Performance / resource knobs (most relevant for large databases such as full TrEMBL)
    argparser.add_argument('--block_size',required=False,default=None,type=float,help='DIAMOND block size (-b), GB of query processed per block. Larger is faster but uses more RAM (default: DIAMOND default)')
    argparser.add_argument('--index_chunks',required=False,default=None,type=int,help='DIAMOND index chunks (-c). Fewer chunks (e.g. 1) is faster but uses more RAM (default: DIAMOND default)')
    argparser.add_argument('--query_cover',required=False,default=None,type=float,help='Minimum percent of the query covered by an alignment. Prunes weak hits and shrinks output (default: off)')
    argparser.add_argument('--min_identity',required=False,default=None,type=float,help='Minimum percent identity of an alignment (DIAMOND --id). Prunes weak hits (default: off)')
    argparser.add_argument('--tmpdir',required=False,default=None,help='Directory for DIAMOND temporary files. Point at fast local disk for best performance (default: DIAMOND default)')
    args = argparser.parse_args(argv)

    query_file_path = args.query
    diamond_database_file_path = args.database
    alignment_output_path = args.output
    threads_to_use = args.threads
    if threads_to_use is None:
        threads_to_use = os.cpu_count()
    sensitivity_mode = args.sensitivity
    evalue_threshold = args.evalue
    max_target_seqs = args.max_target_seqs
    if max_target_seqs == 0:
        max_target_seqs = 999999999

    ## validate
    if not os.path.exists(query_file_path):
        log.error(f'Could not locate query file at path: {query_file_path}')
        return 1
    if not os.path.exists(diamond_database_file_path):
        log.error(f'Could not locate Diamond database file at path: {diamond_database_file_path}')
        return 1
    ##/

    ### Execute diamond blastx
    cmd_diamond_blastx = ['diamond',
                          'blastx',
                          '--query',query_file_path,
                          '--db',diamond_database_file_path,
                          '--out',alignment_output_path,
                          '--max-target-seqs',str(max_target_seqs),
                          '--evalue',str(evalue_threshold),
                          '--outfmt','6','qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend','sstart','send','evalue','bitscore','qstrand','qseq_gapped','sseq_gapped']

    # add sensitivity mode (skip if 'default' to use DIAMOND's built-in default, or 'fast' which is the same)
    if sensitivity_mode not in ('default','fast'):
        cmd_diamond_blastx += ['--'+sensitivity_mode]
    # threads (default: all cores)
    if threads_to_use is not None:
        cmd_diamond_blastx += ['--threads',str(threads_to_use)]
    # performance / resource knobs
    if args.block_size is not None:
        cmd_diamond_blastx += ['--block-size',str(args.block_size)]
    if args.index_chunks is not None:
        cmd_diamond_blastx += ['--index-chunks',str(args.index_chunks)]
    if args.query_cover is not None:
        cmd_diamond_blastx += ['--query-cover',str(args.query_cover)]
    if args.min_identity is not None:
        cmd_diamond_blastx += ['--id',str(args.min_identity)]
    if args.tmpdir is not None:
        cmd_diamond_blastx += ['--tmpdir',args.tmpdir]

    log.info(f'Running diamond blastx (sensitivity={sensitivity_mode}, threads={threads_to_use})')
    time_start = time.time()
    completed = subprocess.run(cmd_diamond_blastx)
    elapsed = time.time() - time_start
    if completed.returncode != 0:
        log.error(f'diamond blastx failed (exit code {completed.returncode}). Attempted command: {cmd_diamond_blastx}')
        return completed.returncode
    log.info(f'diamond blastx finished in {elapsed:.1f} s')
    ###/

    ### Validate
    if not (os.path.exists(alignment_output_path) and os.path.getsize(alignment_output_path) > 0):
        log.error('Could not locate output alignment, it seems that diamond did not run successfully')
        log.error(f'Attempted command: {cmd_diamond_blastx}')
        return 1
    ###/

    return 0


if __name__ == '__main__':
    sys.exit(main())