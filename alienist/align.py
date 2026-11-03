#!/usr/bin/env python3

import argparse
import os
import sys
import json
import shutil
import subprocess
import logging
import time
import tempfile

from alienist import cli_args
from alienist import global_functions

from alienist import provenance as provenance_module


software_description = '''
                        Align input query to a built Diamond database
                        Wraps Diamond blastx
                        '''

log = logging.getLogger('alienist.align')


def _read_fasta(path):
    seqs = {}
    name = None
    buf = []
    with global_functions.open_maybe_gzip(path) as fo:
        for ln, line in enumerate(fo, 1):
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(buf)
                parts = line[1:].split()
                if not parts:
                    # a bare '>' used to raise an IndexError traceback from here
                    raise ValueError(f'{path}: empty FASTA header on line {ln}')
                name = parts[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = ''.join(buf)
    return seqs


# A tiled alignment guarantees that any feature no longer than the overlap is fully
# contained in at least one tile (consecutive tiles start step=tile-overlap apart, so a
# feature up to `overlap` bp always fits inside one window). Features longer than the
# overlap that cross a tile boundary can be split and missed. This is the recommended
# floor for the overlap: a typical bacterial gene plus a foreign insertion.
_TILING_RECOMMENDED_MIN_OVERLAP = 5000


# Adaptive tiling defaults (used by `--tile auto`). Tiling only helps when a contig is
# longer than the tile: that is exactly when a per-query --max_target_seqs cap would drop
# real per-gene hits on a single long contig. The 50 kb / 5 kb pair is the documented
# recommendation for bacterial genomes.
_TILE_AUTO_SIZE = 50000
_TILE_AUTO_OVERLAP = 5000


def choose_tiling(contig_lengths, tile=_TILE_AUTO_SIZE, overlap=_TILE_AUTO_OVERLAP):
    """Pick a (tile, overlap) for `--tile auto` from the query contig lengths, or
    (None, None) to skip tiling. Tiling is skipped when the longest contig already fits
    in a single tile (no long contig to break up). Pure/testable."""
    if not contig_lengths:
        return (None, None)
    if max(contig_lengths) <= tile:
        return (None, None)
    return (tile, overlap)


def tiling_feature_guard(tile, overlap):
    """Return (fatal_error, warnings) for a tiling configuration.

    fatal_error is a string when the configuration cannot produce tiles at all
    (overlap >= tile), else None. warnings is a list of advisory strings about the
    largest feature the configuration guarantees to keep intact. Pure/testable."""
    if overlap < 0:
        # a negative overlap makes the step exceed the tile size, leaving gaps of
        # sequence between tiles that would never be aligned
        return (f'--tile_overlap ({overlap}) must be non-negative', [])
    if overlap >= tile:
        return (f'--tile ({tile}) must be larger than --tile_overlap ({overlap})', [])
    warnings = []
    warnings.append(
        f'tiling keeps features up to the overlap ({overlap} bp) intact; a gene or '
        f'insertion longer than {overlap} bp that crosses a tile boundary may be split '
        f'and missed. Raise --tile_overlap above the largest expected feature if needed.')
    if overlap < _TILING_RECOMMENDED_MIN_OVERLAP:
        warnings.append(
            f'--tile_overlap ({overlap}) is below the recommended {_TILING_RECOMMENDED_MIN_OVERLAP} bp; '
            f'features between {overlap} and {_TILING_RECOMMENDED_MIN_OVERLAP} bp are at greater risk of '
            f'being split across a tile boundary.')
    return (None, warnings)


def _empty_fasta_records(path, max_listed=5):
    """(count, first few IDs) of the records with a header but no sequence. DIAMOND
    stops on such a record with only "Missing fields in input line", so find it here
    and name it. Streams the whole file, since the record can be anywhere in it."""
    count = 0
    listed = []
    current = None
    has_seq = False

    def close_record():
        nonlocal count
        if current is not None and not has_seq:
            count += 1
            if len(listed) < max_listed:
                listed.append(current)

    with global_functions.open_maybe_gzip(path) as fo:
        for line in fo:
            if line.startswith('>'):
                close_record()
                header = line[1:].strip()
                current = header.split()[0] if header else ''
                has_seq = False
            elif line.strip():
                has_seq = True
    close_record()
    return count, listed


def _validate_query_fasta(path, sample_bases=2000):
    """Lightweight sanity check of the blastx query FASTA. Returns an error string for a
    fatal problem (empty / no FASTA header), or None. Warns (does not fail) when the
    query looks like protein rather than nucleotide, since blastx expects DNA."""
    seq_chars = []
    saw_header = False
    with global_functions.open_maybe_gzip(path) as fo:
        first = fo.read(1)
        if not first:
            return 'query FASTA is empty'
        rest = first + fo.read(1 << 16)
    for line in rest.splitlines():
        if line.startswith('>'):
            saw_header = True
        elif line.strip():
            seq_chars.append(line.strip())
            if sum(len(s) for s in seq_chars) >= sample_bases:
                break
    if not saw_header:
        return 'query FASTA has no ">" header line (is it FASTA?)'
    sample = ''.join(seq_chars).upper()
    if sample:
        acgtn = sum(sample.count(b) for b in 'ACGTNU')
        if acgtn / len(sample) < 0.7:
            log.warning('query does not look like nucleotide sequence (many non-ACGTN '
                        'residues); `alienist align` runs DIAMOND blastx, which expects a '
                        'DNA/RNA query, not protein.')
    num_empty, empty_ids = _empty_fasta_records(path)
    if num_empty:
        return (f'{num_empty} record(s) have a header but no sequence '
                f'(e.g. {", ".join(map(repr, empty_ids))}); DIAMOND rejects these, so remove them')
    return None


def build_parser():
    """Construct the argument parser. Split out from main() so tests can
    inspect the real options rather than hand-building a Namespace."""
    argparser = argparse.ArgumentParser(description=software_description)
    argparser.add_argument('-q','--query',required=True,help='Path to query file')
    argparser.add_argument('-d','-db','--database','--db',required=True,help='Path to Diamond database')
    argparser.add_argument('-o','--output',required=True,help='Path to output alignment file')
    argparser.add_argument('-t','--threads',required=False,default=None,type=cli_args.positive_int,help='Threads to pass to Diamond aligner (default: all available cores)')
    argparser.add_argument('--sensitivity',required=False,default='sensitive',choices=('fast','default','mid-sensitive','sensitive','more-sensitive','very-sensitive','ultra-sensitive'),help='DIAMOND sensitivity mode (default: "sensitive"). Lower sensitivity is much faster against large databases. "fast" is DIAMOND\'s --fast mode (faster than "default", DIAMOND >= 2.0.12)')
    argparser.add_argument('--evalue',required=False,default=1e-5,type=cli_args.positive_float,help='E-value threshold for DIAMOND (default: 1e-5)')
    argparser.add_argument('--max_target_seqs',required=False,default=0,type=cli_args.non_negative_int,help='Maximum target sequences reported PER QUERY SEQUENCE; 0 = exhaustive. For a whole-genome contig this is per-contig (not per-gene), so a low value drops real hits -> default 0. For speed on whole genomes use --tile (per-tile coverage) or the "screen" two-pass workflow (default: 0 = exhaustive)')
    # Fast whole-genome mode: tile long contigs so the per-query cap applies per tile (per region),
    # giving per-gene coverage without an exhaustive search over a single huge contig.
    argparser.add_argument('--tile',required=False,default=None,help='Tile contigs into windows of this many bp and align each tile, remapping hits back to genome coordinates. Makes whole-genome alignment fast with per-region coverage. An integer sets the tile size (recommended ~50000 for bacterial genomes); "auto" picks a size from the genome (50000/5000, skipped when no contig exceeds one tile) (default: off)')
    argparser.add_argument('--tile_overlap',required=False,default=None,type=cli_args.non_negative_int,help='Overlap (bp) between adjacent tiles (default: 5000). This is the largest feature the tiling guarantees to keep intact: a gene or insertion up to this length is always fully contained in at least one tile, but anything longer that crosses a boundary may be split and missed. Set it above the largest expected gene+insertion (default: 5000)')
    # Performance / resource knobs (most relevant for large databases such as full TrEMBL)
    argparser.add_argument('--block_size',required=False,default=None,type=cli_args.positive_float,help='DIAMOND block size (-b), GB of query processed per block. Larger is faster but uses more RAM (default: DIAMOND default)')
    argparser.add_argument('--index_chunks',required=False,default=None,type=cli_args.positive_int,help='DIAMOND index chunks (-c). Fewer chunks (e.g. 1) is faster but uses more RAM (default: DIAMOND default)')
    argparser.add_argument('--query_cover',required=False,default=None,type=cli_args.percent,help='Minimum percent of the query covered by an alignment. Prunes weak hits and shrinks output (default: off)')
    argparser.add_argument('--min_identity',required=False,default=None,type=cli_args.percent,help='Minimum percent identity of an alignment (DIAMOND --id). Prunes weak hits (default: off)')
    argparser.add_argument('--tmpdir',required=False,default=None,help='Directory for DIAMOND temporary files. Point at fast local disk for best performance (default: DIAMOND default)')
    return argparser


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    ### Parse input arguments
    argparser = build_parser()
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
    # DIAMOND appends '.dmnd' when the database argument lacks the suffix, so a
    # database built as `-o mydb` is on disk as mydb.dmnd; accept either form
    resolved_db = global_functions.resolve_dmnd_path(diamond_database_file_path)
    if resolved_db is None:
        log.error(f'Could not locate Diamond database file at path: {diamond_database_file_path}')
        return 1
    diamond_database_file_path = resolved_db
    # validate inputs before checking for the external tool, so an obviously bad query
    # is reported as such regardless of whether DIAMOND happens to be installed
    query_error = _validate_query_fasta(query_file_path)
    if query_error:
        log.error(f'invalid query file {query_file_path}: {query_error}')
        return 1
    # resolve --tile (an integer, "auto", or off) as part of input validation, before the
    # external-tool check, so a bad --tile value is reported regardless of DIAMOND presence
    tile_size = None
    # None means "not specified", so `--tile auto` may choose; an explicit value
    # is always honoured (auto used to silently overwrite it)
    tile_overlap_explicit = args.tile_overlap is not None
    tile_overlap = args.tile_overlap if tile_overlap_explicit else _TILE_AUTO_OVERLAP
    seqs = None
    if args.tile is not None:
        try:
            seqs = _read_fasta(query_file_path)
        except ValueError as exc:
            log.error(str(exc))
            return 1
        if str(args.tile).lower() == 'auto':
            tile_size, auto_overlap = choose_tiling([len(s) for s in seqs.values()])
            if tile_size is None:
                log.info('--tile auto: no contig exceeds a single tile; aligning whole (no tiling)')
            else:
                if tile_overlap_explicit and auto_overlap != tile_overlap:
                    log.warning(f'--tile auto would use overlap {auto_overlap}, keeping the '
                                f'explicit --tile_overlap {tile_overlap}')
                else:
                    tile_overlap = auto_overlap
                log.info(f'--tile auto: tile={tile_size} overlap={tile_overlap}')
        else:
            try:
                tile_size = int(args.tile)
            except (TypeError, ValueError):
                log.error(f'--tile must be an integer or "auto" (got {args.tile!r})')
                return 1
            if tile_size <= 0:
                # 0 is falsy and would silently skip the tiling block entirely
                log.error(f'--tile must be a positive integer or "auto" (got {args.tile!r})')
                return 1
    if shutil.which('diamond') is None:
        log.error('DIAMOND not found on PATH. Install it (e.g. `mamba install -c bioconda diamond`) '
                  'and ensure `diamond` is callable.')
        return 1

    # create the output directory up front (also needed for the tiling temp file)
    output_dir = os.path.dirname(os.path.abspath(alignment_output_path))
    try:
        os.makedirs(output_dir, exist_ok=True)
    except OSError as exc:
        log.error(f'could not create output directory {output_dir}: {exc}')
        return 1

    ## Tiling: rewrite the query into overlapping tiles so the per-query cap is per-region.
    tile_origin = None        # tile header -> {contig, offset}
    diamond_query = query_file_path
    tmp_tiles = None
    if tile_size:
        regions = []
        fatal, tile_warnings = tiling_feature_guard(tile_size, tile_overlap)
        if fatal:
            log.error(fatal)
            return 1
        for msg in tile_warnings:
            log.warning(msg)
        step = tile_size - tile_overlap
        for contig, seq in seqs.items():
            start = 1
            while start <= len(seq):
                end = min(len(seq), start + tile_size - 1)
                regions.append((contig, start, end))
                if end >= len(seq):
                    break
                start += step
        records, tile_origin = global_functions.extract_regions(seqs, regions, padding=0)
        tmp_tiles = tempfile.NamedTemporaryFile('w', suffix='.tiles.fasta', delete=False, dir=os.path.dirname(os.path.abspath(alignment_output_path)) or '.')
        try:
            for header, sub in records:
                tmp_tiles.write(f'>{header}\n{sub}\n')
            tmp_tiles.close()
        except OSError:
            # a disk-full while writing the tiles used to leave the temp file behind
            tmp_tiles.close()
            os.remove(tmp_tiles.name)
            raise
        diamond_query = tmp_tiles.name
        log.info(f'Tiling: {len(seqs)} contig(s) -> {len(regions)} tiles of {tile_size} bp (overlap {tile_overlap})')

    ### Execute diamond blastx
    diamond_out = alignment_output_path if tile_origin is None else (alignment_output_path + '.tiles')
    cmd_diamond_blastx = ['diamond',
                          'blastx',
                          '--query',diamond_query,
                          '--db',diamond_database_file_path,
                          '--out',diamond_out,
                          '--max-target-seqs',str(max_target_seqs),
                          '--evalue',str(evalue_threshold),
                          '--outfmt','6','qseqid','sseqid','pident','length','mismatch','gapopen','qstart','qend','sstart','send','evalue','bitscore','qstrand','qseq_gapped','sseq_gapped']

    # add sensitivity mode: 'default' is DIAMOND's unflagged mode; every other
    # value is a DIAMOND flag, INCLUDING 'fast' (--fast, a distinct mode faster
    # than the default since DIAMOND 2.0.12). 'fast' used to be treated as the
    # default too, so screen's fast pass ran in default mode while its sidecar
    # recorded "fast".
    if sensitivity_mode != 'default':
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
    try:
        try:
            completed = subprocess.run(cmd_diamond_blastx)
        except FileNotFoundError:
            log.error('DIAMOND not found on PATH when launching the alignment.')
            return 1
        elapsed = time.time() - time_start
        if completed.returncode != 0:
            log.error(f'diamond blastx failed (exit code {completed.returncode}). Attempted command: {cmd_diamond_blastx}')
            return completed.returncode
        log.info(f'diamond blastx finished in {elapsed:.1f} s')

        ## If tiled: remap tile hits back to genome coordinates and de-duplicate overlap-zone hits.
        ## The de-duplication is overlap-aware: the same gene found in adjacent tiles yields
        ## HSPs whose boundaries differ slightly, so an exact-coordinate comparison would
        ## keep both and double-count the hit downstream.
        if tile_origin is not None:
            rows = []
            with open(diamond_out) as fo:
                for line in fo:
                    line = line.rstrip('\n')
                    if line:
                        rows.append(line.split('\t'))
            remapped = global_functions.remap_blast_coordinates(rows, tile_origin)
            deduped = global_functions.dedupe_tiled_hits(remapped)
            if len(deduped) < len(remapped):
                log.info(f'Tile de-duplication removed {len(remapped) - len(deduped)} overlap-zone duplicate hit(s)')
            with open(alignment_output_path, 'w') as fo:
                for r in deduped:
                    fo.write('\t'.join(r) + '\n')
    finally:
        # remove tiling temp files on every path (success, DIAMOND failure, interrupt)
        if tmp_tiles is not None and os.path.exists(tmp_tiles.name):
            os.unlink(tmp_tiles.name)
        if tile_origin is not None and os.path.exists(diamond_out):
            os.unlink(diamond_out)

    ### Validate. DIAMOND exited 0 above, so an empty output file is a legitimate
    ### zero-hit result (small query, unrelated database, strict thresholds) and
    ### must not be misreported as an alignment failure.
    if not os.path.exists(alignment_output_path):
        log.error('Could not locate output alignment, it seems that diamond did not run successfully')
        log.error(f'Attempted command: {cmd_diamond_blastx}')
        return 1
    if os.path.getsize(alignment_output_path) == 0:
        log.warning('The alignment produced no hits; the output file is empty')
    # an output named .gz is written gzip, as every reader assumes from the name
    if alignment_output_path.endswith('.gz'):
        global_functions.gzip_in_place(alignment_output_path)

    ### Write a provenance sidecar so `alienist parse` can record how this alignment
    ### was produced (DIAMOND version + command + input checksums).
    align_info = {
        'tool': 'alienist align',
        'timestamp_utc': provenance_module.utc_timestamp(),
        'environment': provenance_module.environment(),
        'diamond_version': provenance_module.diamond_version(),
        'command': cmd_diamond_blastx,
        'query_fasta': provenance_module.file_provenance(query_file_path),
        'diamond_database': provenance_module.file_provenance(diamond_database_file_path, checksum=False),
        'alignment_output': provenance_module.file_provenance(alignment_output_path),
        'parameters': {
            'sensitivity': sensitivity_mode,
            'evalue': evalue_threshold,
            'max_target_seqs': args.max_target_seqs,          # as given (0 = exhaustive)
            'max_target_seqs_effective': max_target_seqs,     # value passed to DIAMOND
            'threads': threads_to_use,
            'tile_requested': args.tile,
            'tile': tile_size,
            'tile_overlap': tile_overlap if tile_size else None,
        },
    }
    try:
        with global_functions.atomic_write(alignment_output_path + '.align_info.json') as fo:
            json.dump(align_info, fo, indent=2)
    except OSError as exc:
        log.warning(f'could not write alignment provenance sidecar: {exc}')

    return 0


if __name__ == '__main__':
    sys.exit(main())
