#!/usr/bin/env python3
"""Two-pass / tiered screening workflow.

Aligning a whole assembly at high DIAMOND sensitivity against a large database
(e.g. full UniProt TrEMBL) is slow. Most of the assembly is resolved confidently
by a fast pass; only the regions that look like unidentified insertions need a
sensitive search. This orchestrator therefore:

  1. aligns all contigs with a fast DIAMOND pass and assigns organisms,
  2. extracts the query regions of large insertions whose inserted sequence the
     fast pass could not identify,
  3. re-aligns only those (small) sub-regions at high sensitivity,
  4. merges the two alignment sets and runs the final analysis.

The expensive sensitive search is thus restricted to a tiny fraction of the
query, preserving detection sensitivity where it matters while avoiding a
sensitive search over the whole assembly.

It reuses the existing `align` and `parse` submodules (run as subprocesses) and
the coordinate helpers in global_functions; parse.py internals are unchanged.
"""

import argparse
import os
import sys
import subprocess
import logging
import shutil

from Bio import SeqIO

try:
    from alienist import global_functions
    from alienist import taxonomy as taxonomy_module
    from alienist.classify import sourmash_available
except ImportError:
    import global_functions
    import taxonomy as taxonomy_module
    from classify import sourmash_available


software_description = '''
                        Two-pass screening: fast organism assignment over the whole
                        assembly, then a sensitive re-alignment restricted to
                        unidentified insertion regions.
                        '''

log = logging.getLogger('alienist.screen')


def _run_module(module, module_args):
    """Run a alienist submodule as a subprocess; return the CompletedProcess."""
    return subprocess.run([sys.executable, '-m', 'alienist.' + module] + module_args)


def _read_regions(regions_file):
    """Read a parse .ins_regions.tsv into a list of (contig, start, end)."""
    regions = []
    with open(regions_file) as fo:
        fo.readline()   # header  # skip header
        for line in fo:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 3:
                continue
            regions.append((fields[0], int(fields[1]), int(fields[2])))
    return regions


def _write_fasta(records, path):
    with open(path, 'w') as fo:
        for header, seq in records:
            fo.write(f'>{header}\n{seq}\n')


def _read_blast_rows(path):
    rows = []
    with open(path) as fo:
        for line in fo:
            line = line.rstrip('\n')
            if line:
                rows.append(line.split('\t'))
    return rows


# parse options screen forwards verbatim to the FINAL parse when given (None = use
# parse's own default). Kept explicit so `screen --help` stays honest about what is
# and is not forwarded.
PASSTHROUGH_PARSE_OPTIONS = ('taxdump', 'foreign_rank_threshold', 'expected_ident',
                             'min_donor_identity', 'lca_margin', 'min_ins_del_size',
                             'region_merge_gap', 'composition_window',
                             'composition_step', 'composition_fdr')


def pass1_align_args(args, fast_database, pass1_blast):
    """Command line for the fast whole-assembly align pass. Tiles (default: auto) so
    the per-query hit cap applies per tile rather than per contig -- a closed genome
    is a single query, and an untiled cap of N would truncate the entire genome to
    N subject proteins. Pure/testable."""
    cmd = ['-q', args.query, '-d', fast_database, '-o', pass1_blast,
           '--sensitivity', args.fast_sensitivity,
           '--max_target_seqs', str(args.fast_max_target_seqs)]
    if str(args.fast_tile).lower() != 'off':
        cmd += ['--tile', str(args.fast_tile)]
    if args.threads is not None:
        cmd += ['--threads', str(args.threads)]
    return cmd


def final_parse_args(args, merged_blast):
    """Command line for the final parse over the merged alignments, forwarding every
    supported pass-through option that was given. Pure/testable."""
    cmd = ['-i', merged_blast, '-s', args.metadata, '-o', args.output, '-b', args.basename,
           '--query', args.query, '--metadata_format', args.metadata_format]
    if args.do_not_split_id:
        cmd.append('--do_not_split_id')
    # --threads is a DIAMOND setting; parse's --threads forks that many worker
    # processes AFTER the metadata dict and hit index are built, so forwarding a
    # DIAMOND-sized value (e.g. 64) can exhaust memory on a large database.
    # The parse worker count is a separate, explicit decision.
    if args.parse_threads is not None:
        cmd += ['--threads', str(args.parse_threads)]
    for name in PASSTHROUGH_PARSE_OPTIONS:
        value = getattr(args, name)
        if value is not None:
            cmd += ['--' + name, str(value)]
    cmd += final_parse_extra_flags(args.sourmash_db, not args.no_composition_scan)
    return cmd


def classify_args_for(args):
    """Command line for the optional nucleotide-layer classify step, forwarding the
    sketch parameters (--scaled/--ksize) -- the NCBI-viruses database needs
    --scaled 50 to keep prophage resolution. Pure/testable."""
    cmd = ['-i', args.output, '-b', args.basename, '-q', args.query,
           '--sourmash_db'] + list(args.sourmash_db)
    if args.scaled is not None:
        cmd += ['--scaled', str(args.scaled)]
    if args.ksize is not None:
        cmd += ['--ksize', str(args.ksize)]
    return cmd


def final_parse_extra_flags(sourmash_db, composition_scan):
    """Extra flags for screen's final parse. parse runs the compositional anomaly scan by
    default (broadening detection to non-coding foreign DNA the protein search misses), so
    this only opts OUT when requested; the nucleotide layer's ROIs (--emit_ins_regions) are
    added when a sourmash database is supplied. Pure/testable."""
    flags = []
    if not composition_scan:
        flags.append('--no_composition_scan')
    if sourmash_db:
        flags.append('--emit_ins_regions')
    return flags


def build_parser():
    """Construct the argument parser. Split out from main() so tests can
    inspect the real options rather than hand-building a Namespace."""
    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-q', '--query', required=True, help='Path to query FASTA file (the assembly)')
    argparser.add_argument('-d', '-db', '--database', '--db', required=True, help='Path to the full DIAMOND database (used for the sensitive second pass)')
    argparser.add_argument('--fast_database', required=False, default=None, help='Path to a reduced/representative DIAMOND database for the fast first pass (e.g. built with "alienist cluster"). Defaults to the full database')
    argparser.add_argument('-s', '--metadata', required=True, help='Path to metadata database for the parse step (.sql/.dat/.tsv)')
    argparser.add_argument('-o', '--output', required=True, help='Path to output folder')
    argparser.add_argument('-b', '--basename', required=False, default='out', help='Basename for output files (default: "out")')
    argparser.add_argument('-t', '--threads', required=False, default=None, type=int, help='Threads for DIAMOND, in both alignment passes (default: all cores)')
    argparser.add_argument('--parse_threads', required=False, default=None, type=int, help='Worker processes for the parse steps. Separate from --threads because parse forks after loading the metadata database, so a DIAMOND-sized thread count can exhaust memory (default: parse\'s own default of 1)')

    argparser.add_argument('--fast_sensitivity', required=False, default='fast',
                           choices=('fast', 'default', 'mid-sensitive', 'sensitive', 'more-sensitive', 'very-sensitive', 'ultra-sensitive'),
                           help='Sensitivity for the first (whole-assembly) pass (default: "fast")')
    argparser.add_argument('--sensitive_sensitivity', required=False, default='very-sensitive',
                           choices=('fast', 'default', 'mid-sensitive', 'sensitive', 'more-sensitive', 'very-sensitive', 'ultra-sensitive'),
                           help='Sensitivity for the second (insertion-region) pass (default: "very-sensitive")')
    argparser.add_argument('--fast_max_target_seqs', required=False, default=25, type=int, help='max-target-seqs for the fast pass. Applies per tile (the fast pass tiles by default, see --fast_tile), so it approximates per-region coverage (default: 25)')
    argparser.add_argument('--sensitive_max_target_seqs', required=False, default=25, type=int, help='max-target-seqs for the sensitive pass (default: 25)')
    argparser.add_argument('--fast_tile', required=False, default='auto', help='Tiling for the fast pass, passed to align --tile: an integer tile size, "auto", or "off". DIAMOND\'s hit cap is per query sequence, so without tiling a closed genome (one contig) would be capped to --fast_max_target_seqs hits in total (default: "auto")')
    argparser.add_argument('--region_padding', required=False, default=0, type=int, help='Flanking bp added around each insertion region before the sensitive pass (default: 0)')
    argparser.add_argument('--metadata_format', required=False, default='auto', choices=('auto', 'uniprot_dat', 'uniprot_sql', 'tsv'), help='Metadata format passed to parse (default: auto)')
    argparser.add_argument('--do_not_split_id', required=False, default=False, action='store_true', help='Passed through to parse (see parse --help)')
    argparser.add_argument('--keep_intermediate', required=False, default=False, action='store_true', help='Keep the intermediate work directory (default: remove it)')
    argparser.add_argument('--sourmash_db', required=False, default=None, nargs='+', help='Optional: after the final parse, run "alienist classify" on the flagged regions against one or more sourmash nucleotide databases (e.g. GTDB + NCBI-viruses) to name foreign DNA with no protein hit (requires the "classify" extra)')
    argparser.add_argument('--no_composition_scan', required=False, default=False, action='store_true', help='Do not run the compositional anomaly scan in the final parse. By default screen (the thorough workflow) runs it to detect non-coding foreign DNA the protein search misses (default: run it)')
    argparser.add_argument('--scaled', required=False, default=None, type=int, help='Passed to classify when --sourmash_db is given: query sketch scaled factor. Use 50 when the NCBI-viruses database is included (default: classify\'s default)')
    argparser.add_argument('--ksize', required=False, default=None, type=int, help='Passed to classify when --sourmash_db is given: sourmash k-mer size; must match the database (default: classify\'s default)')

    # options forwarded verbatim to the final parse when given (see parse --help for
    # semantics; defaults are parse's own)
    argparser.add_argument('--taxdump', required=False, default=None, help='Passed to parse: NCBI taxdump directory for rank-aware family/genus resolution and graded foreign calls')
    argparser.add_argument('--foreign_rank_threshold', required=False, default=None, choices=tuple(taxonomy_module.STANDARD_RANKS), help='Passed to parse (needs --taxdump): divergence rank at or above which an insertion is called foreign')
    argparser.add_argument('--expected_ident', required=False, default=None, type=float, help='Passed to parse: minimum identity threshold for organism assignment')
    argparser.add_argument('--min_donor_identity', required=False, default=None, type=float, help='Passed to parse: minimum identity for secondary (non-host) organism candidates')
    argparser.add_argument('--lca_margin', required=False, default=None, type=float, help='Passed to parse: identity margin for the per-contig LCA tie set')
    argparser.add_argument('--min_ins_del_size', required=False, default=None, type=int, help='Passed to parse: minimum size in bp to classify an insertion/deletion as "large"')
    argparser.add_argument('--region_merge_gap', required=False, default=None, type=int, help='Passed to parse: merge candidate foreign features within this many bp')
    argparser.add_argument('--composition_window', required=False, default=None, type=int, help='Passed to parse: composition-scan window size in bp')
    argparser.add_argument('--composition_step', required=False, default=None, type=int, help='Passed to parse: composition-scan step size in bp')
    argparser.add_argument('--composition_fdr', required=False, default=None, type=float, help='Passed to parse: composition-scan Benjamini-Hochberg q-value cutoff')

    return argparser


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = build_parser()
    args = argparser.parse_args(argv)

    ## validate inputs
    for label, path in (('query', args.query), ('database', args.database), ('metadata', args.metadata)):
        if not os.path.exists(path):
            log.error(f'Could not locate {label} at path: {path}')
            return 1
    # the fast pass uses the reduced database if provided, otherwise the full one
    fast_database = args.fast_database if args.fast_database is not None else args.database
    if args.fast_database is not None and not os.path.exists(args.fast_database):
        log.error(f'Could not locate fast_database at path: {args.fast_database}')
        return 1
    if args.taxdump is not None and not os.path.isdir(args.taxdump):
        log.error(f'Could not locate taxdump directory at path: {args.taxdump}')
        return 1
    # check the optional nucleotide layer's requirements NOW, not after the whole
    # pipeline has run: a missing sourmash or database would otherwise surface only
    # after hours of alignment
    if args.sourmash_db:
        if not sourmash_available():
            log.error('--sourmash_db was given but sourmash is not on PATH. '
                      'Install with: pip install "alienist[classify]"')
            return 1
        missing_dbs = [d for d in args.sourmash_db if not os.path.exists(d)]
        if missing_dbs:
            log.error(f'sourmash database(s) not found: {missing_dbs}')
            return 1

    threads_args = ['--threads', str(args.threads)] if args.threads is not None else []
    parse_threads_args = (['--threads', str(args.parse_threads)]
                          if args.parse_threads is not None else [])
    common_parse_format = ['--metadata_format', args.metadata_format]
    if args.do_not_split_id:
        common_parse_format += ['--do_not_split_id']

    if not os.path.exists(args.output):
        os.makedirs(args.output)
    workdir = os.path.join(args.output, args.basename + '_screen_work')
    if not os.path.exists(workdir):
        os.makedirs(workdir)

    pass1_blast = os.path.join(workdir, 'pass1.blast')
    pass1_parse_dir = os.path.join(workdir, 'pass1_parse')
    regions_file = os.path.join(pass1_parse_dir, 'p1.ins_regions.tsv')
    regions_fasta = os.path.join(workdir, 'regions.fasta')
    pass2_blast = os.path.join(workdir, 'pass2.blast')
    merged_blast = os.path.join(workdir, 'merged.blast')

    # remove intermediates left by a previous --keep_intermediate run: a stale
    # pass2.blast would otherwise be remapped through THIS run's origin map,
    # silently placing its alignments at wrong genome coordinates
    for stale in (pass1_blast, regions_fasta, pass2_blast, merged_blast):
        if os.path.exists(stale):
            os.remove(stale)

    ### Pass 1: fast alignment over the whole assembly (against the reduced db if given)
    log.info(f'Pass 1: fast DIAMOND alignment over the whole assembly '
             f'(db={fast_database}, tile={args.fast_tile}, '
             f'max_target_seqs={args.fast_max_target_seqs} per tile)')
    rc = _run_module('align', pass1_align_args(args, fast_database, pass1_blast)).returncode
    if rc != 0:
        log.error('Fast alignment pass failed')
        return rc

    ### Parse pass 1 to assign organisms and emit unidentified-insertion regions
    log.info('Parsing fast pass and emitting candidate insertion regions')
    # pass 1 only needs the candidate ROIs; skip the composition scan (it re-runs, with the
    # full genome context, in the final parse) and it has no --query here anyway
    rc = _run_module('parse', ['-i', pass1_blast, '-s', args.metadata, '-o', pass1_parse_dir,
                               '-b', 'p1', '--emit_ins_regions', '--no_composition_scan']
                     + common_parse_format + parse_threads_args).returncode
    if rc != 0:
        log.error('Parsing of the fast pass failed')
        return rc

    ### Pass 2: sensitive re-alignment of insertion regions (best-effort enhancement)
    regions = _read_regions(regions_file) if os.path.exists(regions_file) else []
    remapped_rows = []
    if regions:
        log.info(f'Found {len(regions)} unidentified insertion region(s); running sensitive second pass')
        sequences = {rec.id: rec.seq for rec in SeqIO.parse(args.query, 'fasta')}
        records, origin_map = global_functions.extract_regions(sequences, regions, padding=args.region_padding)
        if records:
            _write_fasta(records, regions_fasta)
            rc = _run_module('align', ['-q', regions_fasta, '-d', args.database, '-o', pass2_blast,
                                       '--sensitivity', args.sensitive_sensitivity,
                                       '--max_target_seqs', str(args.sensitive_max_target_seqs)] + threads_args).returncode
            if rc != 0:
                # do not continue silently with fast-pass-only results labelled as
                # a completed two-pass screen
                log.error('Sensitive alignment pass failed')
                return rc
            if os.path.exists(pass2_blast) and os.path.getsize(pass2_blast) > 0:
                remapped_rows = global_functions.remap_blast_coordinates(_read_blast_rows(pass2_blast), origin_map)
                log.info(f'Sensitive pass produced {len(remapped_rows)} additional alignment(s)')
            else:
                log.info('Sensitive pass produced no additional alignments (continuing with the fast-pass alignments)')
    else:
        log.info('No unidentified insertion regions; skipping the sensitive second pass')

    ### Merge alignments (fast pass + remapped sensitive hits)
    shutil.copyfile(pass1_blast, merged_blast)
    if remapped_rows:
        with open(merged_blast, 'a') as fo:
            for row in remapped_rows:
                fo.write('\t'.join(row) + '\n')

    ### Final analysis on the merged alignments
    log.info('Final analysis on the merged alignments')
    rc = _run_module('parse', final_parse_args(args, merged_blast)).returncode
    if rc != 0:
        log.error('Final parse failed')
        return rc

    ### Optional nucleotide layer: name foreign DNA with no protein hit
    if args.sourmash_db:
        log.info('Classifying flagged regions with the nucleotide layer (sourmash)')
        rc = _run_module('classify', classify_args_for(args)).returncode
        if rc != 0:
            log.warning('Nucleotide-layer classification failed (continuing); see messages above')

    ## cleanup
    if not args.keep_intermediate:
        shutil.rmtree(workdir, ignore_errors=True)
    else:
        log.info(f'Intermediate files kept in: {workdir}')

    log.info('Screening complete')
    return 0


if __name__ == '__main__':
    sys.exit(main())
