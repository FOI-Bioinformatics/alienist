#!/usr/bin/env python3
"""Two-pass / tiered screening workflow.

Aligning a whole assembly at high DIAMOND sensitivity against a large database
(e.g. full UniProt TrEMBL) is slow. Most of the assembly is resolved confidently
by a fast pass; only the regions that look like unidentified insertions need a
sensitive search. This orchestrator therefore:

  1. aligns all contigs with a fast DIAMOND pass and assigns organisms,
  2. extracts the query regions of large insertions whose inserted sequence the
     fast pass could not identify (and, with a reduced --fast_database, those it
     identified, since it can only name a cluster representative),
  3. re-aligns only those (small) sub-regions at high sensitivity,
  4. merges the two alignment sets and runs the final analysis.

The expensive sensitive search is thus restricted to a tiny fraction of the
query, preserving detection sensitivity where it matters while avoiding a
sensitive search over the whole assembly.

It reuses the existing `align` and `parse` submodules (run as subprocesses) and
the coordinate helpers in global_functions; parse.py internals are unchanged.
"""

import argparse
import json
import os
import sys
import subprocess
import logging
import shutil


from alienist import cli_args
from alienist import global_functions
from alienist import provenance as provenance_module
from alienist.classify import sourmash_available


software_description = '''
                        Two-pass screening: fast organism assignment over the whole
                        assembly, then a sensitive re-alignment restricted to
                        unidentified insertion regions.
                        '''

log = logging.getLogger('alienist.screen')

#: parse options screen forwards (derived from the shared definitions)
PASSTHROUGH_PARSE_OPTIONS = cli_args.PASSTHROUGH_PARSE_OPTIONS


def _run_module(module, module_args):
    """Run a alienist submodule as a subprocess; return the CompletedProcess."""
    return subprocess.run([sys.executable, '-m', 'alienist.' + module] + module_args)


def _read_sidecar(alignment_path):
    """The .align_info.json `align` wrote next to `alignment_path`, or None."""
    cand = alignment_path + '.align_info.json'
    if not os.path.exists(cand):
        return None
    try:
        with open(cand) as fo:
            return json.load(fo)
    except (OSError, ValueError) as exc:
        log.warning(f'could not read alignment provenance sidecar {cand}: {exc}')
        return None


def _write_merged_sidecar(merged_blast, pass1_blast, pass2_blast):
    """Provenance sidecar for the merged alignment: its own checksum plus the
    sidecars of the passes it was assembled from (pass 2 only when it ran)."""
    passes = [{'pass': 'fast', 'alignment': pass1_blast, 'provenance': _read_sidecar(pass1_blast)}]
    if pass2_blast is not None:
        passes.append({'pass': 'sensitive', 'alignment': pass2_blast,
                       'provenance': _read_sidecar(pass2_blast)})
    first = next((p['provenance'] for p in passes if p['provenance']), None) or {}
    info = {
        'tool': 'alienist screen',
        'timestamp_utc': provenance_module.utc_timestamp(),
        'diamond_version': first.get('diamond_version'),
        'alignment_output': provenance_module.file_provenance(merged_blast),
        'passes': passes,
    }
    try:
        with global_functions.atomic_write(merged_blast + '.align_info.json') as fo:
            json.dump(info, fo, indent=2)
    except OSError as exc:
        log.warning(f'could not write merged alignment provenance sidecar: {exc}')


def identified_insert_regions(ins_tsv):
    """The (contig, start, end) spans of the insertions a parse identified, from its
    .ins.tsv, without repeats. An absent file is an empty list."""
    seen = {}
    for row in global_functions.read_tsv(ins_tsv):
        try:
            start, end = row['ins_loci_coordinates'].split('-')
            seen[(row['ins_loci_name'], int(start), int(end))] = None
        except (KeyError, ValueError):
            continue
    return list(seen)


def widen_to_containing_hits(spans, pass1_blast):
    """Each (contig, start, end) widened to the fast-pass alignments that contain it,
    that is, to the host gene the insert interrupts. Overlapping results are merged,
    since the sensitive pass would otherwise report their hits more than once. The
    fast-pass file is streamed once; a span no alignment contains stays as it is."""
    by_contig = {}
    for contig, start, end in spans:
        by_contig.setdefault(contig, []).append([start, end, start, end])
    with open(pass1_blast) as fo:
        for line in fo:
            fields = line.split('\t', 8)
            if len(fields) < 8 or fields[0] not in by_contig:
                continue
            a, b = int(fields[6]), int(fields[7])
            lo, hi = min(a, b), max(a, b)
            for span in by_contig[fields[0]]:
                if lo <= span[0] and span[1] <= hi:
                    span[2], span[3] = min(span[2], lo), max(span[3], hi)
    widened = []
    for contig, contig_spans in by_contig.items():
        current = None
        for _, _, lo, hi in sorted(contig_spans, key=lambda s: s[2:]):
            if current is not None and lo <= current[1]:
                current[1] = max(current[1], hi)
                continue
            current = [lo, hi]
            widened.append((contig, current))
    return [(contig, span[0], span[1]) for contig, span in widened]


def second_pass_regions(args, pass1_parse_dir, pass1_blast):
    """The regions the sensitive pass re-aligns.

    Always the insertions the fast pass could not identify. With a reduced
    --fast_database also those it did identify: a reduced database holds a cluster
    representative rather than the closest protein, so the insert is named after the
    representative. On the example assembly the E. coli AmpC insert was reported as
    AMPC_YEREN at 57% identity while the full database holds AMPC_ECOLI at 100%.
    parse keeps the candidate with the highest identity within the insert, so the
    closer protein replaces the representative once the merged alignment holds it.

    The host gene the insert interrupts is re-aligned as well, as a query of its own.
    The reduced database may hold only a relative of that gene; re-aligning the insert
    alone then lets the donor outrank the host across that range, and on the example it
    made E. coli the largest organism on a Francisella contig. The insert stays a
    separate query because --sensitive_max_target_seqs applies per query: homologues of
    the host gene filled all 25 places of the wider one and left out AMPC_ECOLI."""
    regions = global_functions.read_ins_regions(os.path.join(pass1_parse_dir, 'p1.ins_regions.tsv'))
    if args.fast_database is None or args.fast_database == args.database:
        return regions
    identified = identified_insert_regions(os.path.join(pass1_parse_dir, 'p1.ins.tsv'))
    if not identified:
        return regions
    log.info(f'{len(identified)} insertion(s) identified against the reduced fast database '
             'will be re-aligned against the full database, with their host genes')
    widened = widen_to_containing_hits(identified, pass1_blast)
    # dict: keeps the order and drops a span listed twice
    return list(dict.fromkeys(regions + identified + widened))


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


def _drop_fast_pass_duplicates(pass1_blast, remapped_rows, regions=None):
    """Remove sensitive-pass rows that only repeat what the fast pass found.

    A row lying mostly inside an insertion region (`regions`, the unpadded
    (contig, start, end) spans) is kept: identifying that content is what the
    sensitive pass is for -- including a hit to the same protein as the host's
    HSP, which spans the gap and so used to "overlap" it. A row lying mostly in
    the padded flanks is dropped when a fast-pass hit covers at least half of
    it, whatever that hit's subject is called: with --fast_database the flank
    genes come back under different IDs (UniRef vs UniProt), which the old
    same-subject test never matched. The fast-pass file is streamed once,
    keeping only the spans on the contigs the sensitive pass reported."""
    contigs = {r[0] for r in remapped_rows}
    if not contigs:
        return remapped_rows
    by_contig = {}
    for contig, start, end in regions or ():
        by_contig.setdefault(contig, []).append((min(start, end), max(start, end)))
    covered = {}
    with open(pass1_blast) as fo:
        for line in fo:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 8 or fields[0] not in contigs:
                continue
            a, b = int(fields[6]), int(fields[7])
            covered.setdefault(fields[0], []).append((min(a, b), max(a, b)))
    kept = []
    for row in remapped_rows:
        a, b = int(row[6]), int(row[7])
        lo, hi = min(a, b), max(a, b)
        need = (hi - lo + 1) / 2.0
        inside = sum(max(0, min(hi, e) - max(lo, s) + 1) for s, e in by_contig.get(row[0], []))
        if inside >= need:
            kept.append(row)
            continue
        if any(min(hi, e) - max(lo, s) + 1 >= need for s, e in covered.get(row[0], [])):
            continue
        kept.append(row)
    return kept


# parse options screen forwards verbatim to the FINAL parse when given (None = use
# parse's own default). Kept explicit so `screen --help` stays honest about what is
# and is not forwarded.


# Target proteins kept per kilobase of a fast-pass query unit (a tile, or a
# whole contig when untiled). DIAMOND's --max-target-seqs is per query sequence,
# and a 50 kb tile holds about 50 genes: the former flat cap of 25 per tile kept
# fewer targets than there are genes, so a family with many near-identical
# database members (the Bacillus Cry toxins in Swiss-Prot) took every slot of its
# tile. On the example assembly that left 33 Francisella hits on contig 019
# instead of 214, made Bacillus the contig's host, and flagged the whole 150 kb
# Francisella contig as a foreign contaminant. Four per kb (200 per 50 kb tile)
# restores the host there at no measurable alignment cost; DIAMOND's own
# per-region cap (--range-culling) needs frameshift mode, which changes the
# alignment strings parse reads, so it is not an option.
FAST_TARGETS_PER_KB = 4
_FAST_TARGET_FLOOR = 25


def _longest_contig(query_path):
    try:
        return max((len(rec.seq) for rec in global_functions.iter_fasta_records(query_path)),
                   default=0)
    except (OSError, ValueError):
        return 0


def resolve_fast_target_cap(args):
    """The fast pass's --max_target_seqs: the explicit value when given, else
    FAST_TARGETS_PER_KB per kilobase of the largest query unit DIAMOND will see
    -- the tile size, the auto tile size (contigs shorter than it are aligned
    whole), or with tiling off the longest contig."""
    if args.fast_max_target_seqs is not None:
        return args.fast_max_target_seqs
    from alienist import align as align_module
    tile = str(args.fast_tile).lower()
    if tile == 'auto':
        unit = align_module._TILE_AUTO_SIZE
    elif tile == 'off':
        unit = _longest_contig(args.query)
    else:
        try:
            unit = int(tile)
        except ValueError:
            unit = align_module._TILE_AUTO_SIZE   # align rejects the value itself
    return max(_FAST_TARGET_FLOOR, -(-unit * FAST_TARGETS_PER_KB // 1000))


def pass1_align_args(args, fast_database, pass1_blast):
    """Command line for the fast whole-assembly align pass. Tiles (default: auto) so
    the per-query hit cap applies per tile rather than per contig -- a closed genome
    is a single query, and an untiled cap of N would truncate the entire genome to
    N subject proteins. Pure/testable."""
    cmd = ['-q', args.query, '-d', fast_database, '-o', pass1_blast,
           '--sensitivity', args.fast_sensitivity,
           '--max_target_seqs', str(resolve_fast_target_cap(args))]
    if str(args.fast_tile).lower() != 'off':
        cmd += ['--tile', str(args.fast_tile)]
    if args.threads is not None:
        cmd += ['--threads', str(args.threads)]
    return cmd


def pass2_align_args(args, regions_fasta, pass2_blast):
    """Command line for the sensitive second pass over the extracted regions.

    A pure helper mirroring pass1_align_args, so --sensitive_sensitivity and
    --sensitive_max_target_seqs are reachable by a test. They were built inline
    in main() and so had no coverage at all.
    """
    cmd = ['-q', regions_fasta, '-d', args.database, '-o', pass2_blast,
           '--sensitivity', args.sensitive_sensitivity,
           '--max_target_seqs', str(args.sensitive_max_target_seqs)]
    if args.threads is not None:
        cmd += ['--threads', str(args.threads)]
    return cmd


def pass1_parse_args(args, pass1_blast, pass1_parse_dir):
    """Command line for the fast-pass parse, whose only job is to emit the
    unidentified-insertion regions for the sensitive pass. It skips the
    composition scan (which re-runs with the full genome context in the final
    parse; there is no --query here anyway) and forwards the options that decide
    which regions are emitted (cli_args.PASS1_PARSE_OPTIONS). Pure/testable."""
    # the fast pass aligns against the fast database, so its subjects are named
    # the way --fast_metadata names them (UniRef90_* for a UniRef database); the
    # main metadata's format setting does not describe that file
    if args.fast_metadata:
        metadata, metadata_format = args.fast_metadata, 'auto'
    else:
        metadata, metadata_format = args.metadata, args.metadata_format
    cmd = ['-i', pass1_blast, '-s', metadata, '-o', pass1_parse_dir, '-b', 'p1',
           '--emit_ins_regions', '--no_composition_scan',
           '--metadata_format', metadata_format]
    if args.do_not_split_id:
        cmd.append('--do_not_split_id')
    if args.parse_threads is not None:
        cmd += ['--threads', str(args.parse_threads)]
    cmd += cli_args.forwarded_parse_args(args, stage='pass1')
    return cmd


def final_parse_args(args, merged_blast):
    """Command line for the final parse over the merged alignments, forwarding every
    supported pass-through option that was given. Pure/testable."""
    cmd = ['-i', merged_blast, '-s', args.metadata, '-o', args.output, '-b', args.basename,
           '--query', args.query, '--metadata_format', args.metadata_format]
    # the merged alignment holds both namespaces: fast-pass rows named by the
    # fast database, sensitive-pass rows by the main one
    if args.fast_metadata:
        cmd += ['--extra_metadata', args.fast_metadata]
    if args.do_not_split_id:
        cmd.append('--do_not_split_id')
    # --threads is a DIAMOND setting; parse's --threads forks that many worker
    # processes AFTER the metadata dict and hit index are built, so forwarding a
    # DIAMOND-sized value (e.g. 64) can exhaust memory on a large database.
    # The parse worker count is a separate, explicit decision.
    if args.parse_threads is not None:
        cmd += ['--threads', str(args.parse_threads)]
    cmd += cli_args.forwarded_parse_args(args)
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
    # region shaping: classify skips merged regions under 2 kb by default, which
    # is every single-gene insertion; screen could not lower it
    if args.min_region_len is not None:
        cmd += ['--min_region_len', str(args.min_region_len)]
    if args.merge_gap is not None:
        cmd += ['--merge_gap', str(args.merge_gap)]
    if args.min_foreign_bp is not None:
        cmd += ['--min_foreign_bp', str(args.min_foreign_bp)]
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
    argparser.add_argument('-t', '--threads', required=False, default=None, type=cli_args.positive_int, help='Threads for DIAMOND, in both alignment passes (default: all cores)')
    argparser.add_argument('--parse_threads', required=False, default=None, type=cli_args.positive_int, help='Worker processes for the parse steps. Separate from --threads because parse forks after loading the metadata database, so a DIAMOND-sized thread count can exhaust memory (default: parse\'s own default of 1)')

    argparser.add_argument('--fast_metadata', required=False, default=None, help='Metadata for the subjects of --fast_database when it names proteins differently from --database (e.g. the UniRef90 TSV from "alienist download uniref90 --build" next to TrEMBL metadata). The fast pass is parsed with it, and the final parse reads both files. Default: --metadata')
    argparser.add_argument('--fast_sensitivity', required=False, default='fast',
                           choices=('fast', 'default', 'mid-sensitive', 'sensitive', 'more-sensitive', 'very-sensitive', 'ultra-sensitive'),
                           help='Sensitivity for the first (whole-assembly) pass (default: "fast")')
    argparser.add_argument('--sensitive_sensitivity', required=False, default='very-sensitive',
                           choices=('fast', 'default', 'mid-sensitive', 'sensitive', 'more-sensitive', 'very-sensitive', 'ultra-sensitive'),
                           help='Sensitivity for the second (insertion-region) pass (default: "very-sensitive")')
    argparser.add_argument('--fast_max_target_seqs', required=False, default=None, type=cli_args.non_negative_int, help='max-target-seqs for the fast pass (0 = no cap). DIAMOND applies it per query sequence, i.e. per tile (the fast pass tiles by default, see --fast_tile). Default: 4 per kb of tile (200 for the 50 kb auto tile; with tiling off, 4 per kb of the longest contig), so a tile keeps several targets per gene; a flat 25 kept fewer targets than a tile has genes')
    argparser.add_argument('--sensitive_max_target_seqs', required=False, default=25, type=cli_args.non_negative_int, help='max-target-seqs for the sensitive pass (default: 25)')
    argparser.add_argument('--fast_tile', required=False, default='auto', help='Tiling for the fast pass, passed to align --tile: an integer tile size, "auto", or "off". DIAMOND\'s hit cap is per query sequence, so without tiling a closed genome (one contig) would be capped to --fast_max_target_seqs hits in total (default: "auto")')
    argparser.add_argument('--region_padding', required=False, default=0, type=cli_args.non_negative_int, help='Flanking bp added around each insertion region before the sensitive pass (default: 0)')
    argparser.add_argument('--metadata_format', required=False, default='auto', choices=('auto', 'uniprot_dat', 'uniprot_sql', 'tsv'), help='Metadata format passed to parse (default: auto)')
    argparser.add_argument('--do_not_split_id', required=False, default=False, action='store_true', help='Passed through to parse (see parse --help)')
    argparser.add_argument('--keep_intermediate', required=False, default=False, action='store_true', help='Keep the intermediate work directory (default: remove it)')
    argparser.add_argument('--sourmash_db', required=False, default=None, nargs='+', action='extend', help='Optional: after the final parse, run "alienist classify" on the flagged regions against one or more sourmash nucleotide databases (e.g. GTDB + NCBI-viruses) to name foreign DNA with no protein hit (requires the "classify" extra)')
    argparser.add_argument('--no_composition_scan', required=False, default=False, action='store_true', help='Do not run the compositional anomaly scan in the final parse. By default screen (the thorough workflow) runs it to detect non-coding foreign DNA the protein search misses (default: run it)')
    argparser.add_argument('--scaled', required=False, default=None, type=cli_args.positive_int, help='Passed to classify when --sourmash_db is given: query sketch scaled factor. Use 50 when the NCBI-viruses database is included (default: classify\'s default)')
    argparser.add_argument('--ksize', required=False, default=None, type=cli_args.positive_int, help='Passed to classify when --sourmash_db is given: sourmash k-mer size; must match the database (default: classify\'s default)')
    argparser.add_argument('--min_foreign_bp', required=False, default=None, type=cli_args.non_negative_int, help='Passed to classify when --sourmash_db is given: a foreign best match sharing less than this many bp with the region is "weak" and gets no score bonus (default: classify\'s default)')
    argparser.add_argument('--min_region_len', required=False, default=None, type=cli_args.non_negative_int, help='Passed to classify when --sourmash_db is given: skip merged regions shorter than this many bp. classify\'s default (2000) skips most single-gene insertions; lower it to classify them (default: classify\'s default)')
    argparser.add_argument('--merge_gap', required=False, default=None, type=cli_args.non_negative_int, help='Passed to classify when --sourmash_db is given: merge flagged regions within this many bp before classifying (default: classify\'s default)')

    # every parse option screen forwards, declared from the shared definition and
    # defaulted to "unset" so only explicit choices are passed through
    cli_args.add_parse_passthrough_arguments(argparser, defaults=False)
    return argparser


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    argparser = build_parser()
    args = argparser.parse_args(argv)

    ## validate inputs
    for label, path in (('query', args.query), ('metadata', args.metadata),
                        ('fast_metadata', args.fast_metadata)):
        if path is None:
            continue
        if not os.path.exists(path):
            log.error(f'Could not locate {label} at path: {path}')
            return 1
    # DIAMOND databases: accept the implicit .dmnd suffix like `align` does
    # (`screen -d mydb` with mydb.dmnd on disk used to be "Could not locate")
    for label in ('database', 'fast_database'):
        given = getattr(args, label)
        if given is None:
            continue
        resolved = global_functions.resolve_dmnd_path(given)
        if resolved is None:
            log.error(f'Could not locate {label} at path: {given}')
            return 1
        setattr(args, label, resolved)
    # the fast pass uses the reduced database if provided, otherwise the full one
    fast_database = args.fast_database if args.fast_database is not None else args.database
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

    if not os.path.exists(args.output):
        os.makedirs(args.output)
    workdir = os.path.join(args.output, args.basename + '_screen_work')
    if not os.path.exists(workdir):
        os.makedirs(workdir)

    # the work directory's fate is decided here, on every exit path: it used to
    # be removed only after a successful run, so a failed run left it behind
    # regardless of --keep_intermediate
    rc = 1
    try:
        rc = _run_pipeline(args, fast_database, workdir)
    finally:
        if args.keep_intermediate:
            log.info(f'Intermediate files kept in: {workdir}')
        elif rc == 0:
            shutil.rmtree(workdir, ignore_errors=True)
        else:
            shutil.rmtree(workdir, ignore_errors=True)
            log.info('Intermediate files removed; rerun with --keep_intermediate to inspect them')

    if rc == 0:
        log.info('Screening complete')
    return rc


def _run_pipeline(args, fast_database, workdir):
    """The two-pass workflow proper. Returns the exit status; the caller owns the
    work directory."""
    pass1_blast = os.path.join(workdir, 'pass1.blast')
    pass1_parse_dir = os.path.join(workdir, 'pass1_parse')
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
    rc = _run_module('parse', pass1_parse_args(args, pass1_blast, pass1_parse_dir)).returncode
    if rc != 0:
        log.error('Parsing of the fast pass failed')
        if args.fast_database and not args.fast_metadata:
            log.error('If no subject IDs matched the metadata above: the fast pass is parsed '
                      'with --metadata, so a --fast_database that names proteins differently '
                      '(e.g. UniRef) needs --fast_metadata')
        return rc

    ### Pass 2: sensitive re-alignment of insertion regions (best-effort enhancement)
    regions = second_pass_regions(args, pass1_parse_dir, pass1_blast)
    remapped_rows = []
    if regions:
        log.info(f'Found {len(regions)} insertion region(s) to re-align; running sensitive second pass')
        sequences = {rec.id: rec.seq for rec in global_functions.iter_fasta_records(args.query)}
        records, origin_map = global_functions.extract_regions(sequences, regions, padding=args.region_padding)
        if records:
            _write_fasta(records, regions_fasta)
            rc = _run_module('align', pass2_align_args(args, regions_fasta, pass2_blast)).returncode
            if rc != 0:
                # do not continue silently with fast-pass-only results labelled as
                # a completed two-pass screen
                log.error('Sensitive alignment pass failed')
                return rc
            if os.path.exists(pass2_blast) and os.path.getsize(pass2_blast) > 0:
                remapped_rows = global_functions.remap_blast_coordinates(_read_blast_rows(pass2_blast), origin_map)
                # the regions were extracted with their flanks, so the flanking
                # genes' hits come back again; drop the ones the fast pass already
                # holds (parse indexes every row and would count them twice)
                n_before = len(remapped_rows)
                # the insert is searched alone and within its host gene, so a hit can
                # come back twice with the same coordinates
                remapped_rows = list({tuple(row): row for row in remapped_rows}.values())
                remapped_rows = _drop_fast_pass_duplicates(pass1_blast, remapped_rows, regions)
                if n_before != len(remapped_rows):
                    log.info(f'{n_before - len(remapped_rows)} sensitive-pass alignment(s) '
                             'duplicate fast-pass hits over the padded flanks; dropped')
                log.info(f'Sensitive pass produced {len(remapped_rows)} additional alignment(s)')
            else:
                log.info('Sensitive pass produced no additional alignments (continuing with the fast-pass alignments)')
        else:
            # every region named a contig absent from the query, or lay outside it
            log.warning(f'{len(regions)} insertion region(s) were emitted but none could be '
                        'extracted from the query FASTA (contig names or coordinates do not '
                        'match); skipping the sensitive second pass')
    else:
        log.info('No insertion regions to re-align; skipping the sensitive second pass')

    ### Merge alignments (fast pass + remapped sensitive hits)
    # assembled in a temporary file and moved into place, so an interrupted run
    # cannot leave a merged.blast holding only the fast-pass rows
    with global_functions.atomic_write(merged_blast) as fo:
        with open(pass1_blast) as src:
            shutil.copyfileobj(src, fo)
        for row in remapped_rows:
            fo.write('\t'.join(row) + '\n')

    # a provenance sidecar for the merged file, so the final parse's run_info
    # records how BOTH alignment passes were produced instead of finding no
    # sidecar (align wrote pass1.blast.align_info.json / pass2.blast.align_info.json,
    # names the final parse never looks for)
    _write_merged_sidecar(merged_blast, pass1_blast, pass2_blast if remapped_rows else None)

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

    return 0


if __name__ == '__main__':
    sys.exit(main())
