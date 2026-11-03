#!/usr/bin/env python3

import os
import sys
import zlib
import argparse
import contextlib
import sqlite3
import json
import ast
from Bio import SwissProt
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
import multiprocessing
from statistics import mean,median

# Robust import: works when run as a module (python -m alienist.parse) or as a script (python alienist/parse.py)
from alienist import global_functions

from alienist import taxonomy as taxonomy_module

from alienist import regions as regions_module

from alienist import cli_args
from alienist import provenance as provenance_module

try:
    from alienist import __version__ as ALIENIST_VERSION
except ImportError:
    ALIENIST_VERSION = 'unknown'


# The DIAMOND outfmt-6 spec and an example command are in docs/input-formats.md.

# The 15 tab-separated columns Alienist requires from DIAMOND (the outfmt-6 spec above).
DIAMOND_COLUMNS = ('qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
                   'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore',
                   'qstrand', 'qseq_gapped', 'sseq_gapped')
DIAMOND_NUM_COLUMNS = len(DIAMOND_COLUMNS)


class DiamondFormatError(ValueError):
    """Raised when a DIAMOND output line does not match the required column format."""


def split_diamond_line(raw_line, line_number=None):
    """Split one DIAMOND outfmt-6 line into its 15 fields, or raise a clear error.

    Guards against the common mistakes (a default outfmt-6 file with 12 columns, a
    header line, a truncated/blank line) with a message that names the expected format
    rather than a bare ValueError/IndexError from tuple unpacking downstream."""
    fields = raw_line.rstrip('\n').split('\t')
    if len(fields) != DIAMOND_NUM_COLUMNS:
        where = f' on line {line_number}' if line_number is not None else ''
        raise DiamondFormatError(
            f'expected {DIAMOND_NUM_COLUMNS} tab-separated columns from '
            f'`--outfmt 6 {" ".join(DIAMOND_COLUMNS)}`, got {len(fields)}{where}. '
            f'Re-run `alienist align` (or DIAMOND) with that exact --outfmt 6 field list; '
            f'a default outfmt-6 file (12 columns, no qseq_gapped/sseq_gapped) will not work.')
    if len(fields[13]) != len(fields[14]):
        where = f' on line {line_number}' if line_number is not None else ''
        raise DiamondFormatError(
            f'the gapped query and subject sequences differ in length '
            f'({len(fields[13])} vs {len(fields[14])}){where}; the alignment file is '
            f'probably truncated (e.g. DIAMOND was interrupted)')
    return fields


def _check_line_terminated(raw_line, line_number):
    """DIAMOND newline-terminates every row, so an unterminated final line means the
    file was cut off."""
    if not raw_line.endswith('\n'):
        raise DiamondFormatError(
            f'the final line (line {line_number}) is not newline-terminated; the '
            f'alignment file is probably truncated (e.g. DIAMOND was interrupted)')


software_description = '''
                        Classify contigs against UniProt to determine organism and detect foriegn sequences
                        '''

### Parse input arguments
## setup



## Function to execute strategy
@dataclass(frozen=True)
class ParseContext:
    """Read-only lookups and thresholds shared by the assignment functions.

    These were ten module-level globals assigned inside main(). That made parse
    non-reentrant (two runs in one process silently shared state, with no error),
    forced the tests to monkeypatch module attributes, and tied the worker pool to
    the fork start method -- workers inherited the globals by copy-on-write, which
    is why macOS, where fork after BioPython/sqlite is unreliable, falls back to
    sequential and --threads is a no-op there.
    """
    hits: dict                  # diamond idx -> alignment entry
    identity_key: str
    expected_ident: float
    min_donor_ident: float
    lca_margin: float
    taxids_sID_entry: dict      # taxid -> metadata entry (lineage etc.)
    taxids_numBP_tot: dict      # taxid -> total mapped bp, genome-wide
    taxid2organism: dict
    taxonomy_db: object = None  # taxonomy.Taxonomy, or None without --taxdump


def _collect_candidate_hits(ctx, input_diamond_idxs, ident_ignore_thresh, exclude_ranges_with_taxids):
    """First overlap-range pass. Over the query-coordinate overlap ranges of the
    input alignments, collect the candidate hit ranges and identities per taxid
    (the best alignment per taxid within each range; each diamond hit counted once).
    Ranges whose members include an excluded taxid (a previous winner) are skipped.
    Reads its lookups from the ParseContext.
    Returns (taxids_hits_ranges, taxids_hits_idents)."""
    qname_qRanges = {}
    for diamond_idx in input_diamond_idxs:
        diamond_entry = ctx.hits[diamond_idx]
        if diamond_entry[ctx.identity_key] < ident_ignore_thresh:
            continue
        qname = diamond_entry['qname']
        qcoords = diamond_entry['qcoords']
        global_functions.init(qname_qRanges, qname, [])
        qname_qRanges[qname].append([qcoords[0], diamond_idx, qcoords[-1]])

    taxids_hits_ranges = {}   # taxid -> [[qstart, qname, qend], ...]
    taxids_hits_idents = {}   # taxid -> [ident, ...]
    diamond_idxs_data_saved = set()  # so a hit spanning several overlap ranges is counted once
    for qname, qRanges in qname_qRanges.items():
        for rangee in global_functions.computeOvlpRanges_wIdxs(qRanges):
            taxid_diamond_idxs = {}
            for diamond_idx in rangee[1]:
                taxid = ctx.hits[diamond_idx]['taxid']
                global_functions.init(taxid_diamond_idxs, taxid, set())
                taxid_diamond_idxs[taxid].add(diamond_idx)
            # skip a range owned by a previous winner (excluded taxid)
            if set(taxid_diamond_idxs).intersection(exclude_ranges_with_taxids):
                continue
            for taxid, diamond_idxs in taxid_diamond_idxs.items():
                # best alignment for this taxid within this range. Iterate in sorted
                # index order so exact identity ties resolve identically between runs
                # (set iteration order varies with hash randomisation).
                best = max((ctx.hits[i] for i in sorted(diamond_idxs)),
                           key=lambda x: x[ctx.identity_key])
                if best['idx'] not in diamond_idxs_data_saved:
                    global_functions.init(taxids_hits_ranges, taxid, [])
                    taxids_hits_ranges[taxid].append([rangee[0], qname, rangee[-1]])
                    global_functions.init(taxids_hits_idents, taxid, [])
                    taxids_hits_idents[taxid].append(best[ctx.identity_key])
                    diamond_idxs_data_saved.add(best['idx'])
    return taxids_hits_ranges, taxids_hits_idents


def _winner_ranges(ctx, input_diamond_idxs, candidate_winner, exclude_ranges_with_taxids):
    """Second overlap-range pass. Restricted to the winning taxid (and any excluded
    previous winners), compute the winner's merged query ranges and the set of its
    diamond indices, skipping ranges that contain an excluded taxid. Reads the
    ParseContext. Returns (qRanges_winner, diamond_idxs_winner)."""
    qname_qRanges = {}
    for diamond_idx in input_diamond_idxs:
        diamond_entry = ctx.hits[diamond_idx]
        taxid = diamond_entry['taxid']
        if taxid != candidate_winner and taxid not in exclude_ranges_with_taxids:
            continue
        qname = diamond_entry['qname']
        qcoords = diamond_entry['qcoords']
        global_functions.init(qname_qRanges, qname, [])
        qname_qRanges[qname].append([qcoords[0], diamond_idx, qcoords[-1]])

    qRanges_winner = {}       # qname -> merged winner ranges
    diamond_idxs_winner = set()
    for qname, qRanges in qname_qRanges.items():
        for rangee in global_functions.computeOvlpRanges_wIdxs(qRanges):
            taxid_diamond_idxs = {}
            for diamond_idx in rangee[1]:
                taxid = ctx.hits[diamond_idx]['taxid']
                global_functions.init(taxid_diamond_idxs, taxid, set())
                taxid_diamond_idxs[taxid].add(diamond_idx)
            if set(taxid_diamond_idxs).intersection(exclude_ranges_with_taxids):
                continue
            for taxid, diamond_idxs in taxid_diamond_idxs.items():
                # chain to the previous range if adjacent, else start a new one
                if qname in qRanges_winner and qRanges_winner[qname][-1][-1] == rangee[0]:
                    qRanges_winner[qname][-1][-1] = rangee[-1]
                else:
                    global_functions.init(qRanges_winner, qname, [])
                    qRanges_winner[qname].append([rangee[0], rangee[-1]])
                diamond_idxs_winner.update(diamond_idxs)
                # invariant: after the exclude filter, only the winner taxid remains.
                # Raise (not sys.exit) so a failure in a multiprocessing worker
                # propagates cleanly to the parent instead of exiting the child and
                # hanging the pool.
                if taxid != candidate_winner:
                    raise RuntimeError(
                        f'winner-range invariant violated: encountered taxid {taxid} '
                        f'while collecting ranges for winner {candidate_winner}')
    return qRanges_winner, diamond_idxs_winner


def _taxid_order(taxid):
    """Total order over taxids (numeric when possible), used as the last tie-break so
    that equal candidates resolve identically whatever the alignment row order."""
    text = str(taxid)
    return (0, int(text), '') if text.isdigit() else (1, 0, text)


def get_winner(ctx,input_diamond_idxs,expected_ident=90,ident_ignore_thresh=0,exclude_ranges_with_taxids=None):
    """
    Arguments:
        input_diamond_idxs: The input alignment indexes to assign "winner organism"
        expected_ident: When performing final candidate assignment, give the expected similarity. This prevents "blurring out" in regions where poor alignments exist.
        ident_ignore_thresh: Ignore alignments below this identity. Used to filter out very poor alignments. In the default case, this variable can be left untouched
        exclude_ranges_with_taxids: taxids of which the alignment query coordinate ranges should be excluded. I.e., the winner of a previous run can be input to discover best hits to other organisms.
    """
    # None rather than a shared set() default: a mutable default is created once
    # at definition time and would be shared by every call
    if exclude_ranges_with_taxids is None:
        exclude_ranges_with_taxids = set()
    # pre-compute means to avoid redundant computation during sort
    def _precompute_sort_key(items):
        # rank by (number of proteins assigned, mean identity, total mapped bp).
        # An identity-first variant existed but no caller could select it -- the
        # parameter was never passed -- so the branch was unreachable while the
        # docstring advertised it as an option.
        precomputed = {taxid: mean(idents) for taxid, idents in items.items()}
        # lowest taxid last: DIAMOND's row order varies between runs, and exact ties
        # (e.g. strains with identical hits) would otherwise follow it.
        return lambda entry: (-len(entry[1]), -precomputed[entry[0]],
                              -ctx.taxids_numBP_tot[entry[0]], _taxid_order(entry[0]))

    # First pass: candidate hit ranges/identities per taxid (secondary candidates too),
    # excluding ranges owned by a previous winner.
    _taxids_hits_ranges, taxids_hits_idents = _collect_candidate_hits(
        ctx, input_diamond_idxs, ident_ignore_thresh, exclude_ranges_with_taxids)

    # keep only taxids with at least one hit above the assignment identity threshold
    taxids_hits_idents_filt = {}
    for taxid, idents in taxids_hits_idents.items():
        # inclusive: a hit exactly at --expected_ident passes (consistent with the
        # exclusive < used for ident_ignore_thresh)
        idents_filt = [ident for ident in idents if ident >= expected_ident]
        if idents_filt:
            taxids_hits_idents_filt[taxid] = idents_filt

    # sort candidates: 1/ most proteins assigned, 2/ highest mean identity, 3/ most mapped bp,
    # 4/ lowest taxid (determinism)
    candidates_sorted = sorted(taxids_hits_idents_filt.items(),
                               key=_precompute_sort_key(taxids_hits_idents_filt))
    if not candidates_sorted:
        return False
    candidate_winner = candidates_sorted[0][0]

    # LCA over candidates whose median identity ties with the winner (within lca_margin),
    # exposing taxonomic ambiguity instead of silently committing to one best hit. Median
    # (not mean) for consistency with assignment_confidence and robustness to outliers.
    winner_median_ident = median(taxids_hits_idents_filt[candidate_winner])
    tied_taxids = [taxid for taxid,idents in taxids_hits_idents_filt.items()
                   if median(idents) >= winner_median_ident - ctx.lca_margin]
    tied_taxids.sort(key=_taxid_order)
    tied_lineages = [ctx.taxids_sID_entry[taxid]['organism_classification'] for taxid in tied_taxids
                     if taxid in ctx.taxids_sID_entry]
    lca_lineage = global_functions.lca_of_lineages(tied_lineages)

    # Second pass: the winner's merged query ranges and its diamond indices.
    qRanges_winner, diamond_idxs_winner = _winner_ranges(
        ctx, input_diamond_idxs, candidate_winner, exclude_ranges_with_taxids)
    # union, not a per-segment sum: the merged ranges are boundary-to-boundary
    # segments that share endpoints, so summing each segment's inclusive length
    # counts every join twice
    qRanges_winner_numBP = sum(global_functions.union_bp(ranges)
                               for ranges in qRanges_winner.values())

    return {'winner':candidate_winner,'ranges':qRanges_winner,'numBP':qRanges_winner_numBP,
            'diamond_idxs':diamond_idxs_winner,'lca_lineage':lca_lineage,
            'num_tied_candidates':len(tied_taxids),'tied_taxids':tied_taxids}


## Assign contigs with winner organisms (find best organism, mark regions as "taken", repeat until no new organisms are assigned)
#: Set inside POOL WORKERS ONLY, by _init_worker. The parent never reads it --
#: main() stays reentrant and passes its ParseContext explicitly. This exists
#: because Pool pickles every task's arguments: with the context in the argument
#: tuple and chunksize=1, it was serialised once PER CONTIG (52.7 MB per task on
#: the Francisella benchmark case, so over a gigabyte across its 22 contigs).
#: An initializer sends it once per worker instead.
_WORKER_CTX = None


def _init_worker(ctx):
    global _WORKER_CTX
    _WORKER_CTX = ctx


class ContigAssignmentError(RuntimeError):
    """Per-contig organism assignment failed. Carries the contig name, which a
    bare exception re-raised out of a worker pool does not."""

    def __init__(self, ctg, message):
        super().__init__(ctg, message)
        self.ctg = ctg
        self.message = message

    def __str__(self):
        return f'per-contig assignment failed for contig {self.ctg!r}: {self.message}'


def _assign_winners_task(args_tuple):
    """Pool entry point: the task carries only the contig, not the context."""
    ctg, diamond_idxs = args_tuple
    return _assign_winners_guarded(_WORKER_CTX, ctg, diamond_idxs)


def _assign_winners_guarded(ctx, ctg, diamond_idxs):
    """Run the per-contig assignment and name the contig in any failure. Used by
    both the pool and the sequential path, so the error reads the same in both."""
    try:
        return _assign_winners_for_contig((ctx, ctg, diamond_idxs))
    except ContigAssignmentError:
        raise
    except Exception as exc:
        raise ContigAssignmentError(ctg, f'{type(exc).__name__}: {exc}') from exc


def _assign_winners_for_contig(args_tuple):
    """Worker function for per-contig winner assignment. Compatible with multiprocessing.Pool."""
    ctx, ctg, diamond_idxs = args_tuple
    organisms_winners = {}
    organisms_winner_data = {}
    iterations_organisms = {}
    iteration = 0
    while True:
        # the first winner is the host (needs the full --expected_ident); later winners
        # are candidate foreign organisms and may be admitted at the lower
        # --min_donor_identity so a divergent foreign block still wins its own range.
        ident_thresh = ctx.expected_ident if iteration == 0 else ctx.min_donor_ident
        winner_data = get_winner(ctx,diamond_idxs,expected_ident=ident_thresh,exclude_ranges_with_taxids=organisms_winners)
        if not winner_data:
            break
        organism_winner = winner_data['winner']
        organisms_winners[organism_winner] = iteration
        organisms_winner_data[organism_winner] = winner_data
        iterations_organisms[iteration] = organism_winner
        iteration += 1
    return ctg, {'winners':organisms_winners,'winners_data':organisms_winner_data,'iterations_organisms':iterations_organisms}


##### Functions to get family/genus from a taxid (single) or taxids (dict/array)
# Placeholders for a family/genus that could not be resolved: a lineage too
# short to hold one, or (UniRef) a cluster whose common taxon sits above that
# rank. A placeholder never counts as a family *mismatch* (see families_differ).
UNRESOLVED_FAMILY = 'no_fam'
UNRESOLVED_GENUS = 'no_genus'


def family_is_resolved(family):
    return bool(family) and family != UNRESOLVED_FAMILY


def families_differ(family_a, family_b, lineage_a=None, lineage_b=None):
    """Whether two taxa belong to different families.

    Both resolved: compare the names. One or both unresolved (the placeholder, a
    UniRef cluster whose common taxon sits above family): the names say nothing,
    so decide from the lineages. They differ when the lineages truly diverge --
    a defined, non-zero taxonomic_distance, which for a lineage that stops above
    family means a split at a rank coarser than family. They do not differ when
    one lineage is an ancestor of the other (a class-level cluster above the
    host may be the host's own family, unresolved) or when no lineage is known.

    The first version of this function (PR #81) returned False for ANY
    unresolved family, so a donor resolved only to the class Bacilli inside an
    E. coli gene -- a split at the phylum -- was called native and dropped from
    the foreign regions."""
    if family_is_resolved(family_a) and family_is_resolved(family_b):
        return family_a != family_b
    if not lineage_a or not lineage_b:
        return False
    dist = global_functions.taxonomic_distance(lineage_a, lineage_b)
    return dist is not None and dist > 0


def get_family_genus_from_taxids_input(ctx,input_taxids,return_dict_keys=False,input_is_single=False):
    #
    # Input: a list/set/dict of taxids. If a dictionary is supplied with "return_dict_keys" then the output will have the "value" from the input output in the return as "value"
    # Return: families/genuses of the input
    #
    
    # check if user input a single taxid, then convert it into a single-entry list for code to parse
    if input_is_single:
        input_taxids = [input_taxids]
    
    # get families/genuses at input
    families_found = {}
    genuses_found = {}
    for taxid in input_taxids:
        # copy: the stored lineage is shared via taxids_sID_entry, and appending
        # the placeholder in place would corrupt it for every later reader
        entry = ctx.taxids_sID_entry[taxid]
        lineage = list(entry['organism_classification'])
        if len(lineage) < 1: lineage = [UNRESOLVED_FAMILY, UNRESOLVED_GENUS]
        if len(lineage) < 2: lineage.append(UNRESOLVED_GENUS)
        # positional default (last two lineage entries)
        genus = lineage[-1]
        family = lineage[-2]
        # rank-resolved labels carried by the metadata itself (the family/genus
        # columns uniref_metadata writes from a taxdump). They beat the positional
        # guess, which assumes the lineage ends at the genus; an empty value means
        # the taxon (a cluster's common ancestor) sits above that rank, which is
        # "unresolved", not whatever name happens to sit in that slot.
        if 'rank_family' in entry:
            family = entry['rank_family'] or UNRESOLVED_FAMILY
        if 'rank_genus' in entry:
            genus = entry['rank_genus'] or UNRESOLVED_GENUS
        # rank-aware override when a taxdump is loaded: resolve the true family/genus
        # by rank, falling back to the positional value if the rank is undefined.
        if ctx.taxonomy_db is not None:
            rank_family = ctx.taxonomy_db.name_at_rank(taxid, 'family')
            rank_genus = ctx.taxonomy_db.name_at_rank(taxid, 'genus')
            if rank_family is not None: family = rank_family
            if rank_genus is not None: genus = rank_genus
        
        # check if this key (taxid) has a value (e.g. source) to save
        value = None
        if type(input_taxids) == dict and return_dict_keys:
            value = '||'.join(input_taxids[taxid])
        
        global_functions.init(families_found,family,set())
        global_functions.init(genuses_found,genus,set())
        families_found[family].add(value)
        genuses_found[genus].add(value)
    # check if the return should not be a dict
    if not return_dict_keys:
        families_found = set(families_found)
        genuses_found = set(genuses_found)
    # check if user input a single taxid, then return a single output
    if input_is_single:
        families_found = list(families_found)[0]
        genuses_found = list(genuses_found)[0]
    # return
    return families_found,genuses_found


def resolve_assignment_rank(ctx, winner_taxid, tied_taxids, winner_family, winner_genus, lca_lineage):
    """The finest taxonomic rank an organism assignment is reliable to.

    With a taxdump this is the rank all tied candidates share (the LCA rank).
    Without one it is approximated positionally from the tied-candidate LCA
    lineage: 'genus' if the genus is shared, else 'family', else 'above_family'.
    """
    if ctx.taxonomy_db is not None:
        return ctx.taxonomy_db.common_rank(tied_taxids or [winner_taxid]) or 'unresolved'
    # positional fallback
    if not tied_taxids or len(tied_taxids) <= 1:
        return 'genus'
    lca = lca_lineage or []
    if winner_genus in lca:
        return 'genus'
    if winner_family in lca:
        return 'family'
    return 'above_family'


def assignment_confidence(idents_median):
    """Confidence (high/medium/low) that the reported organism is correct.

    Median hit identity is the sole signal: a genuine, well-covered organism is
    matched at high identity, whereas a reference-bias call (a genus absent from the
    database mapping to its nearest relative) shows a low median even if a few hits
    are strong. The resolved_rank (the rank the tied candidates share) is reported
    separately in the query output as the breadth of taxonomic ambiguity."""
    if idents_median >= global_functions.STAT_PARAMS['assignment_high_identity']:
        return 'high'
    if idents_median >= global_functions.STAT_PARAMS['assignment_medium_identity']:
        return 'medium'
    return 'low'


def build_parser():
    """Construct the argument parser. Split out from main() so tests can
    inspect the real options rather than hand-building a Namespace."""
    argparser = argparse.ArgumentParser(description=software_description)

    argparser.add_argument('-i','--input',required=True,help='Path to diamond output file')
    argparser.add_argument('-s','-db','--db','--database','--swissprot',required=True,help='Path to swissprot/uniprot data file (e.g. "uniprot_sprot.dat" or "uniprot_sprot.sql")')
    argparser.add_argument('-o','--output',required=True,help='Path to output folder')
    argparser.add_argument('-b','--basename',required=False,default='out',help='Basename for output files (default: "out")')

    argparser.add_argument('--do_not_split_id',required=False,default=False,action='store_true',help='If specified, will not split entry name by "|" in metadata. In UniProt, the sequence identifier (.faa) is a subset of the entry_name field. When using custom metadata, use this flag if your sequence collection have "|" signs in sequence headers (default: off)')

    argparser.add_argument('--extra_metadata',required=False,default=None,action='append',help='A further metadata file (any format; detected from the file) for subjects the main metadata does not describe. Repeatable. Used by "screen" when its fast database names proteins differently from the main one (e.g. UniRef90 IDs next to UniProt entry names); an ID in both files takes the main metadata\'s entry')
    argparser.add_argument('--metadata_format',required=False,default='auto',choices=('auto','uniprot_dat','uniprot_sql','tsv'),help='Format of the metadata database file. "auto" detects by file extension: .sql=uniprot_sql, .dat/.dat.gz=uniprot_dat, .tsv/.txt (optionally .gz)=tsv (default: "auto")')

    argparser.add_argument('--identity_key',required=False,default='ident_protein',choices=('ident_protein',),help='Identity strategy to use (default: "ident_protein")')

    argparser.add_argument('--query',required=False,default=None,help='Path to query FASTA file. When provided, enables GC content analysis of detected insertions')
    argparser.add_argument('--threads',required=False,default=1,type=cli_args.positive_int,help='Number of parallel processes for per-contig analysis (default: 1)')
    argparser.add_argument('--emit_ins_regions',required=False,default=False,action='store_true',help='Write <basename>.ins_regions.tsv listing large insertions whose inserted sequence was not identified. Used by the two-pass "screen" workflow to target a sensitive re-alignment (default: off)')
    argparser.add_argument('--composition_scan',required=False,default=False,action='store_true',help='Deprecated / no-op: the compositional anomaly scan now runs by default when --query is given. Kept for backward compatibility')
    argparser.add_argument('--no_composition_scan',required=False,default=False,action='store_true',help='Disable the sliding-window GC/tetranucleotide anomaly scan (<basename>.composition.tsv). The scan runs by default (with --query) to detect non-coding foreign DNA the protein search misses -- genomic islands, prophage, intergenic inserts -- which on the benchmark are the ONLY foreign regions found in several cases. Compositional-only anomalies stay low-confidence candidates unless corroborated (default: scan on)')

    # options shared with `screen`, declared once so a new one is reachable from
    # both entry points by construction (see alienist/cli_args.py)
    cli_args.add_parse_passthrough_arguments(argparser)
    return argparser


@dataclass(frozen=True)
class Indices:
    """Lookups derived from the parsed alignment, built once per run."""
    taxid2organism: dict        # taxid -> organism name
    taxids_sID_entry: dict      # taxid -> a representative metadata entry
    lineages_data: dict         # lineage name -> its upstream lineage, comma-joined
    ctg_diamond_idxs: dict      # contig -> set of alignment indices
    ctg_coord_index: dict       # contig -> [(qstart, qend, idx), ...] sorted by qstart
    ctg_coord_starts: dict      # contig -> [qstart, ...] for bisect
    ctg_coord_max_end: dict     # contig -> running max qend, for the left bound
    taxids_numBP_tot: dict      # taxid -> total mapped bp, genome-wide
    num_organism_taxid_collisions: int


def build_indices(diamond_idx_hits, swissprot_data):
    """Derive every per-taxid and per-contig lookup the analysis needs.

    Pure: depends only on its arguments, so it can be tested without running a
    parse. Extracted from main(), where these structures were built inline and
    were only reachable by running the whole pipeline end to end.
    """
    taxid2organism = {}
    organism2taxid = {}
    taxids_sID_entry = {}
    num_organism_taxid_collisions = 0
    for entry in diamond_idx_hits.values():
        taxid = entry['taxid']
        organism = entry['organism']
        taxid2organism[taxid] = organism
        if organism in organism2taxid and organism2taxid[organism] != taxid:
            num_organism_taxid_collisions += 1
        organism2taxid[organism] = taxid
        if taxid not in taxids_sID_entry:
            taxids_sID_entry[taxid] = swissprot_data[entry['sID']]

    # lineage name -> everything above it, e.g. "Francisella" -> "Bacteria, ..., Francisellaceae"
    lineages_data = {}
    for sID in swissprot_data.values():
        lineage = sID['organism_classification']
        for idx, organism in enumerate(lineage):
            if organism not in lineages_data:
                lineages_data[organism] = ', '.join(lineage[:idx])

    ctg_diamond_idxs = defaultdict(set)
    for entry_idx, entry in diamond_idx_hits.items():
        ctg_diamond_idxs[entry['qname']].add(entry_idx)

    # sorted (qstart, qend, idx) per contig, for the bisect-driven overlap queries
    # during insertion identification
    ctg_coord_index = {}
    for ctg_name, idx_set in ctg_diamond_idxs.items():
        entries = sorted((diamond_idx_hits[idx]['qcoords'][0],
                          diamond_idx_hits[idx]['qcoords'][1], idx) for idx in idx_set)
        ctg_coord_index[ctg_name] = entries
    ctg_coord_starts = {ctg_name: [e[0] for e in entries]
                        for ctg_name, entries in ctg_coord_index.items()}
    # running maximum of qend over the start-sorted entries. A hit that STARTS
    # before an insertion can still overlap it, so the left bound cannot be found
    # by bisecting the starts -- that is why the intended bisect_left optimisation
    # was never wired up. With this array the scan can stop as soon as no earlier
    # entry can still reach the insertion.
    ctg_coord_max_end = {}
    for ctg_name, entries in ctg_coord_index.items():
        running, best = [], 0
        for _s, e, _idx in entries:
            best = max(best, e)
            running.append(best)
        ctg_coord_max_end[ctg_name] = running

    # genome-wide mapped bp per taxid (get_winner's third sort key)
    taxids_numBP_tot = defaultdict(int)
    for entry in diamond_idx_hits.values():
        taxids_numBP_tot[entry['taxid']] += entry['numBP_aligned_noGaps']

    return Indices(taxid2organism=taxid2organism, taxids_sID_entry=taxids_sID_entry,
                   lineages_data=lineages_data, ctg_diamond_idxs=ctg_diamond_idxs,
                   ctg_coord_index=ctg_coord_index, ctg_coord_starts=ctg_coord_starts,
                   ctg_coord_max_end=ctg_coord_max_end,
                   taxids_numBP_tot=taxids_numBP_tot,
                   num_organism_taxid_collisions=num_organism_taxid_collisions)


FOREIGN_REGION_COLUMNS = ('contig', 'start', 'end', 'length', 'evidence_types',
                          'n_evidence', 'top_donor_organism', 'top_donor_family',
                          'host_family', 'host_confidence', 'gc_z', 'tetra_z',
                          'mobility', 'tsd', 'nucleotide_taxon', 'nucleotide_relation',
                          'taxonomic_distance', 'confidence', 'call')


def call_foreign_regions(region_features, ctg_host_info, region_merge_gap=0):
    """Fuse the candidate features into ranked foreign-region calls.

    Returns (rows, summary) where rows are ready to write in
    FOREIGN_REGION_COLUMNS order, ranked by fused confidence.

    Pure: no file handles, no globals. This is the primary scientific output, and
    it previously existed only inside main()'s output-writing block -- so it could
    not be exercised without writing TSVs.
    """
    merged_regions = regions_module.merge_feature_regions(region_features, gap=region_merge_gap)
    scored, summary = [], []
    for reg in merged_regions:
        feats = reg['features']
        host = ctg_host_info.get(reg['contig'], {})
        host_family = host.get('family', '')
        host_conf = host.get('confidence', '')
        # a whole-contig foreign feature carries the genome-level host family
        # (the contig's own dominant family is the foreign donor here)
        fc_feat = next((f for f in feats if f.get('etype') == 'foreign_contig'), None)
        if fc_feat:
            host_family = fc_feat.get('host_family', host_family)
        # aggregate the evidence across the merged features
        tax_feats = [f for f in feats if f.get('tax_distance') is not None]
        donor_feat = max(tax_feats, key=lambda f: f['tax_distance']) if tax_feats else None
        tax_distance = donor_feat['tax_distance'] if donor_feat else None
        top_donor_org = donor_feat.get('donor_org', '') if donor_feat else ''
        top_donor_family = donor_feat.get('donor_family', '') if donor_feat else ''
        gc_zs = [abs(f['gc_z']) for f in feats if f.get('gc_z') is not None]
        tetra_zs = [abs(f['tetra_z']) for f in feats if f.get('tetra_z') is not None]
        gc_z = round(max(gc_zs), 3) if gc_zs else None
        tetra_z = round(max(tetra_zs), 3) if tetra_zs else None
        mobility = next((f.get('mobility') for f in feats if f.get('mobility')), '')
        tsd_flag = any(f.get('tsd') for f in feats)
        # both nucleotide columns are back-populated by `alienist classify`
        # (which also re-scores the affected rows with the relation bonus)
        nucleotide_taxon = ''
        nucleotide_relation = ''
        score, call, n_sig, _evidence = regions_module.score_region(
            tax_distance, host_conf, gc_z, tetra_z, mobility, nucleotide_relation, tsd=tsd_flag)
        length = reg['end'] - reg['start'] + 1
        scored.append((score, [reg['contig'], reg['start'], reg['end'], length,
            ','.join(reg['etypes']), n_sig, top_donor_org, top_donor_family, host_family, host_conf,
            gc_z if gc_z is not None else '', tetra_z if tetra_z is not None else '',
            mobility, 'yes' if tsd_flag else '', nucleotide_taxon, nucleotide_relation,
            tax_distance if tax_distance is not None else '', score, call]))
        summary.append({'contig': reg['contig'], 'start': reg['start'], 'end': reg['end'],
                        'call': call, 'confidence': score, 'etypes': reg['etypes'],
                        'donor': top_donor_family})
    # rank by fused confidence (descending)
    rows = [row for _, row in sorted(scored, key=lambda x: x[0], reverse=True)]
    return rows, summary


def detect_metadata_format(path, requested='auto'):
    """Resolve the metadata format, sniffing the file when 'auto'.

    Extension first (.sql / .tsv / .txt), then an sqlite probe for .dat or an
    unknown extension, falling back to the native UniProt .dat format. Extracted
    from main() so the detection can be exercised without a full run.
    """
    if requested != 'auto':
        return requested
    if path.endswith('.sql'):
        return 'uniprot_sql'
    # a gzipped TSV is still a TSV (the loader decompresses by suffix); it used to
    # fall through to the sqlite probe and then to the .dat parser, which crashed
    if path.endswith(('.tsv', '.txt', '.tsv.gz', '.txt.gz')):
        return 'tsv'
    if path.endswith('.dat.gz'):
        return 'uniprot_dat'     # gzip cannot be sqlite; a plain .dat is still sniffed
    try:
        print('Checking if database is SQL formatted')
        conn = sqlite3.connect(path)
        cursor = conn.cursor()
        cursor.execute("SELECT name FROM sqlite_master WHERE type='table';")
        conn.close()
        print('SQL format detected')
        return 'uniprot_sql'
    except sqlite3.Error:
        print('Database does not seem to be SQL formatted, will proceed assuming it is '
              'the native uniprot .dat file format')
        return 'uniprot_dat'


def collect_subject_ids(alignment_path, do_not_split_id=False):
    """Subject IDs referenced by the alignment (first of two streaming passes).

    The file is streamed twice -- here and during the parse -- rather than
    buffered, so the large gapped sequences are never held in two copies.
    Raises DiamondFormatError on a malformed line; main() turns that into an
    exit code, rather than this returning one from library depth.
    """
    ids = set()
    fo = global_functions.open_maybe_gzip(alignment_path)
    try:
        for ln, line in enumerate(fo):
            if not line.strip():
                continue
            rname = split_diamond_line(line, line_number=ln + 1)[1]
            _check_line_terminated(line, ln + 1)
            ids.add(rname if do_not_split_id else rname.split('|')[-1])
    except (EOFError, zlib.error) as exc:
        raise DiamondFormatError(f'the compressed alignment file is truncated or corrupt ({exc})') from exc
    finally:
        fo.close()
    return ids


class MetadataError(Exception):
    """A metadata database that cannot be used (bad format, missing columns).

    Raised by the loaders so they report a problem rather than returning a CLI
    exit code from library depth; main() catches it once and returns 1.
    """


def load_metadata(path, database_format, wanted_ids):
    """Load the metadata entries referenced by the alignment.

    Dispatches on the resolved format and returns {entry_name: entry}. Raises
    MetadataError when the file cannot be used at all.
    """
    try:
        if database_format == 'uniprot_sql':
            return _load_metadata_sql(path, wanted_ids)
        if database_format == 'uniprot_dat':
            return _load_metadata_dat(path, wanted_ids)
        if database_format == 'tsv':
            return _load_metadata_tsv(path, wanted_ids)
    except sqlite3.Error as exc:
        raise MetadataError(f'{path} is not a usable alienist SQLite metadata database '
                            f'({exc}); build one with `alienist metadata`') from exc
    except SwissProt.SwissProtParserError as exc:
        raise MetadataError(f'{path} could not be read as a UniProt .dat file ({exc}); '
                            'check --metadata_format and that the file is UniProt flat-file format') from exc
    except (EOFError, zlib.error) as exc:
        raise MetadataError(f'{path} is a truncated or corrupt gzip file ({exc}); '
                            'the download or copy is probably incomplete') from exc
    except UnicodeDecodeError as exc:
        raise MetadataError(f'{path} is not a text metadata file ({exc})') from exc
    raise MetadataError(f'unknown metadata format: {database_format}')


def _load_metadata_sql(swissprot_db_file, swissprot_ids_to_import):
    swissprot_data = {}
    # the connection is closed whether the query succeeds or raises, so a corrupt
    # database does not leak a handle (and a lock) to the caller
    with contextlib.closing(sqlite3.connect(swissprot_db_file)) as conn:
        cursor = conn.cursor()

        # SQL query using temp table + JOIN (avoids parameter count limits and batching overhead)
        cursor.execute('CREATE TEMP TABLE tmp_ids (entry_name TEXT PRIMARY KEY)')
        cursor.executemany('INSERT INTO tmp_ids VALUES (?)', [(sid,) for sid in swissprot_ids_to_import])
        # 'description' (protein name) is optional: older databases were built without it.
        has_description = any(row[1] == 'description' for row in cursor.execute('PRAGMA table_info(uniprot)').fetchall())
        desc_col = 'u.description' if has_description else "'' AS description"
        cursor.execute(f'''
            SELECT u.entry_name, u.taxonomy_id, u.organism, u.organism_classification, u.sequence_length, {desc_col}
            FROM uniprot u
            INNER JOIN tmp_ids t ON u.entry_name = t.entry_name
        ''')
        results = cursor.fetchall()
        cursor.execute('DROP TABLE tmp_ids')
    num_malformed_rows = 0
    for result in results:
        entry_name, taxonomy_id, organism, organism_classification, sequence_length, description = result
        # a row with a NULL taxonomy_id or organism_classification would otherwise
        # crash the whole load; skip it (counted) rather than aborting the run
        if taxonomy_id is None or not organism_classification:
            num_malformed_rows += 1
            continue
        try:
            lineage = (json.loads(organism_classification)
                       if str(organism_classification).startswith('[')
                       else ast.literal_eval(organism_classification))
            taxid = int(taxonomy_id)
        except (ValueError, SyntaxError):
            num_malformed_rows += 1
            continue
        swissprot_data[entry_name] = {
            'entry_name': entry_name,
            'taxonomy_id': taxid,
            'organism': organism,
            'organism_classification': lineage,
            'sequence_length': sequence_length,
            'description': description or ''
        }
    if num_malformed_rows:
        print(f'WARNING: skipped {num_malformed_rows} metadata row(s) with a missing/malformed '
              f'taxonomy_id or organism_classification')

    return swissprot_data


def _load_metadata_dat(swissprot_db_file, swissprot_ids_to_import):
    swissprot_data = {}
    ## Import Swissprot db (should be compiled to SQLite database later)
    print('Parsing Uniprot DB-file')

    # open file handle
    swissdb_fo_raw = global_functions.open_maybe_gzip(swissprot_db_file)
    # parse file
    swissdb_fo = SwissProt.parse(swissdb_fo_raw)
    swissprot_data = {} # swissprot_id -> data
    swissprot_ids_not_imported = set() # for IDE stats
    for entry in swissdb_fo:
        sID = entry.entry_name

        # check if this swissprot had an alignment to it
        if not sID in swissprot_ids_to_import:
            swissprot_ids_not_imported.add(sID)
            continue

        # check if this swissprot id was already added. Raise like the other
        # loaders: this used to `return 1`, which main() then took for the
        # metadata dict and died on with a TypeError traceback
        if sID in swissprot_data:
            swissdb_fo_raw.close()
            raise MetadataError(f'duplicate entry_name {sID!r} in {swissprot_db_file}; '
                                'entry names must be unique (is the file a concatenation?)')

        # save only the fields used downstream
        swissprot_data[sID] = {
            'entry_name': entry.entry_name,
            'taxonomy_id': int(entry.taxonomy_id[0]),
            'organism': entry.organism,
            'organism_classification': entry.organism_classification,
            'sequence_length': entry.sequence_length,
            'description': getattr(entry, 'description', '') or '',
        }
    # close file handle
    swissdb_fo_raw.close()
    print('... done!')
    print('Imported '+str(len(swissprot_data))+' swissprot entries and skipped '+str(len(swissprot_ids_not_imported))+' that did not have an alignment')

    return swissprot_data


def _load_metadata_tsv(swissprot_db_file, swissprot_ids_to_import):
    swissprot_data = {}
    print('Parsing TSV metadata file')
    # open file handle
    tsv_fo = global_functions.open_maybe_gzip(swissprot_db_file)
    # parse file
    header_line = tsv_fo.readline().strip('\n').split('\t')
    # validate required columns
    required_columns = {'id','taxonomy_id','organism','organism_classification','sequence_length'}
    missing_columns = required_columns - set(header_line)
    if missing_columns:
        print(f'ERROR: TSV metadata file is missing required columns: {missing_columns}')
        print(f'Required columns: {required_columns}')
        print(f'Found columns: {set(header_line)}')
        print('Terminating!')
        raise MetadataError(
                f'TSV metadata file is missing required columns: {missing_columns}')
    # get column indices
    col_idx = {col: idx for idx, col in enumerate(header_line)}
    # read data
    num_ids_not_imported = 0
    num_malformed_rows = 0
    try:
        for line in tsv_fo:
            line = line.strip('\n')
            if not line.strip():
                continue    # blank line (commonly a trailing one)
            fields = line.split('\t')
            # every positional read is guarded: a short row used to raise an
            # uncaught IndexError whenever `id` was not the first column
            try:
                sID = fields[col_idx['id']]
            except IndexError:
                num_malformed_rows += 1
                continue
            # check if this ID had an alignment to it
            if sID not in swissprot_ids_to_import:
                num_ids_not_imported += 1
                continue
            # check for duplicates
            if sID in swissprot_data:
                print(f'WARNING: duplicate entry for ID {sID} in TSV metadata. Skipping.')
                continue
            # a row with a short field list or a non-integer taxonomy_id/sequence_length
            # is skipped (counted) rather than aborting the whole load, mirroring the
            # SQL loader's handling of malformed rows
            try:
                # parse organism_classification from semicolon-separated to list
                org_class_raw = fields[col_idx['organism_classification']]
                taxonomy_id = int(fields[col_idx['taxonomy_id']])
                sequence_length = int(fields[col_idx['sequence_length']])
                organism = fields[col_idx['organism']]
            except (ValueError, IndexError):
                num_malformed_rows += 1
                continue
            org_class = [x.strip() for x in org_class_raw.split(';') if x.strip()]
            # optional protein name/description (for mobility-element corroboration)
            desc = ''
            for desc_col in ('protein_name', 'description'):
                if desc_col in col_idx and col_idx[desc_col] < len(fields):
                    desc = fields[col_idx[desc_col]]
                    break
            # save
            swissprot_data[sID] = {
                'entry_name': sID,
                'taxonomy_id': taxonomy_id,
                'organism': organism,
                'organism_classification': org_class,
                'sequence_length': sequence_length,
                'description': desc
            }
            # optional rank-resolved family/genus (uniref_metadata --taxdump).
            # Present-but-empty is meaningful (unresolved at that rank), so the
            # key is set whenever the column exists.
            for rank_col, key in (('family', 'rank_family'), ('genus', 'rank_genus')):
                if rank_col in col_idx:
                    idx = col_idx[rank_col]
                    swissprot_data[sID][key] = fields[idx].strip() if idx < len(fields) else ''
    finally:
        tsv_fo.close()
    print(f'Imported {len(swissprot_data)} entries from TSV metadata, skipped {num_ids_not_imported} without alignments')
    if num_malformed_rows:
        print(f'WARNING: skipped {num_malformed_rows} malformed TSV metadata row(s) '
              '(short field list or non-integer taxonomy_id/sequence_length)')

    return swissprot_data


def parse_diamond_hits(alignment_path, swissprot_data, do_not_split_id=False, warn_cap=10):
    """Second streaming pass: build the alignment-entry index.

    Returns {idx: entry}. Rows whose subject is absent from the metadata, whose
    alignment length is zero, or whose metadata protein length is unusable are
    skipped and counted; per-line warnings are capped at warn_cap with a summary
    at the end, because a database/metadata mismatch would otherwise print
    millions of lines. Raises DiamondFormatError on a malformed line.
    """
    print('Parsing DIAMOND output (pass 2)')
    diamond_idx_hits = {} # idx -> diamond entry
    num_in_DB = 0
    num_not_in_DB = 0
    num_strand_mismatch = 0
    num_bad_metadata_rows = 0
    diamond_fo = global_functions.open_maybe_gzip(alignment_path)
    for ln,raw_line in enumerate(diamond_fo):
        if not raw_line.strip():
            continue
        try:
            qname,rname,perc_ident,alen,num_MM,num_GO,qstart,qend,rstart,rend,evalue,bitscore,reported_strand,qseq,rseq = split_diamond_line(raw_line, line_number=ln + 1)
            _check_line_terminated(raw_line, ln + 1)
        except DiamondFormatError:
            diamond_fo.close()
            raise

        perc_ident = float(perc_ident)
        alen,num_MM,num_GO = map(int,[alen,num_MM,num_GO])
        qstart,qend,rstart,rend = map(int,[qstart,qend,rstart,rend])
        evalue = float(evalue)
        bitscore = float(bitscore)
        # check if correct coords/seq for strand
        strand = '+'
        tmp_qstart = qstart
        tmp_qend = qend
        if tmp_qstart > tmp_qend:
            strand = '-'
            qstart = tmp_qend
            qend = tmp_qstart

            rseq = rseq[::-1]
            qseq = qseq[::-1]

        if not strand == reported_strand: # ensure that this logic match diamond output
            num_strand_mismatch += 1
            if num_strand_mismatch <= warn_cap:
                print(f'WARNING: reported strand does not match coordinate-derived strand at line {ln+1}')
                if num_strand_mismatch == warn_cap:
                    print('WARNING: further strand-mismatch warnings suppressed; a total count is reported at the end of parsing')
        # get the sID from rname
        sID = rname.split('|')[-1] # the sID is the last entry in e.g. "sp|Q9HI70|NDRZ_THEAC"
        if do_not_split_id: # check if the user has custom dataset with "|" signs in the .faa sequence header
            sID = rname
        # verify that sID exists in database
        if not sID in swissprot_data:
            num_not_in_DB += 1
            if num_not_in_DB <= warn_cap:
                print('WARNING: did not find swissprot ID in the database: '+sID)
                if num_not_in_DB == warn_cap:
                    print('WARNING: further missing-ID warnings suppressed; a total count is reported at the end of parsing (a large count indicates an alignment/metadata database mismatch)')
            continue
        else:
            num_in_DB += 1
        # get some swissprot data
        sID_data = swissprot_data[sID]
        rlen = sID_data['sequence_length'] # length of protein in swissdb
        organism = sID_data['organism']

        taxid = sID_data['taxonomy_id']
        # guard against a zero-length alignment or a missing/invalid protein length in
        # the metadata (e.g. a NULL sequence_length row): skip the row instead of
        # aborting the whole run on a division error
        if alen == 0 or not isinstance(rlen, (int, float)) or isinstance(rlen, bool) or rlen <= 0:
            num_bad_metadata_rows += 1
            if num_bad_metadata_rows <= warn_cap:
                print(f'WARNING: skipping alignment line {ln+1} (alignment length {alen}, metadata protein length {rlen!r})')
                if num_bad_metadata_rows == warn_cap:
                    print('WARNING: further bad-row warnings suppressed; a total count is reported at the end of parsing')
            continue
        # compute aln_fraction
        aln_frac = alen/rlen
        # compute identity based on mismatches and without gaps (gaps can be inserted sequences and an insertion of e.g. 1kbp will drastically reduce the reported "perc_ident")
        ident_MM = ((alen - num_MM) / alen ) * 100
        # compute identity to overall protein, i.e. partial matches will recieve great punishment for not covering the full protien
        ident_protein = min(aln_frac,1) * ident_MM  # use "min" to never give bonuses to inserted sequences (it will increase the rcoords span and thus the "r_aln_frac" becomes >1)
        # compute number of base pairs excluding gaps (insertion/deletion)
        q_numBP_gaps = qseq.count('-')
        r_numBP_gaps = rseq.count('-')
        numBP_gaps = q_numBP_gaps + r_numBP_gaps
        numBP_aligned_noGaps = len(qseq) - numBP_gaps
        # save
        tmp_save = {'qname':qname,'qcoords':[qstart,qend],
                    'sID':sID,'rname':rname,'rcoords':[rstart,rend],
                    'perc_ident':perc_ident,'num_MM':num_MM,'num_GO':num_GO,
                    'ident_MM':ident_MM,'ident_protein':ident_protein,
                    'alen':alen, 'r_aln_frac':aln_frac,'strand':strand,
                    'numBP_aligned_noGaps':numBP_aligned_noGaps,'numBP_gaps':numBP_gaps,
                    'r_numBP_gaps':r_numBP_gaps,'q_numBP_gaps':q_numBP_gaps,
                    'eval':evalue,'bitscore':bitscore,
                    'idx':'diamond:'+str(ln),
                    'taxid':taxid,'organism':organism,
                    'rseq':rseq,'qseq':qseq}

        diamond_idx_hits[tmp_save['idx']] = tmp_save
    diamond_fo.close()
    print('... done! Parsed '+str(num_in_DB)+' entries')
    if num_not_in_DB:
        print(f'WARNING: {num_not_in_DB} alignment line(s) had subject IDs absent from the metadata database')
    if num_bad_metadata_rows:
        print(f'WARNING: {num_bad_metadata_rows} alignment line(s) skipped for zero alignment length or invalid metadata protein length')
    if num_strand_mismatch:
        print(f'WARNING: {num_strand_mismatch} alignment line(s) had a reported strand inconsistent with their coordinates')
    return diamond_idx_hits


def render_run_summary(output_basename, num_contigs, summary_organism_numBP,
                       summary_organism_contigs, summary_num_conflict_contigs,
                       summary_assignment_confidence, summary_insertions,
                       summary_foreign_regions, emit_foreign_regions=True):
    """The human-readable run summary, as a string.

    Rendering and writing were one block in main(), so the wording and the
    ranking could not be checked without running a parse and reading a file.
    """
    out = []
    total_bp = sum(summary_organism_numBP.values())
    out.append(f'Alienist summary for "{output_basename}"\n')
    out.append('='*50+'\n')
    out.append(f'Contigs analysed:        {num_contigs}\n')
    out.append(f'Total assigned bp:       {total_bp}\n')
    out.append(f'Organism conflicts:      {summary_num_conflict_contigs} contig(s) with >1 family/genus\n')
    # per organism, the confidence/resolved rank of its largest assignment
    org_conf = {}
    for bp, organism, rrank, conf in summary_assignment_confidence:
        if organism not in org_conf or bp > org_conf[organism][0]:
            org_conf[organism] = (bp, rrank, conf)
    out.append('\nDominant organism(s) (by assigned bp):\n')
    dominant_ranked = sorted(summary_organism_numBP.items(),key=lambda x: x[1],reverse=True)
    for organism,bp in dominant_ranked[:5]:
        ncontigs = len(summary_organism_contigs[organism])
        _, rrank, conf = org_conf.get(organism, (0, 'unresolved', 'low'))
        out.append(f'  {organism}\t{bp} bp\t{ncontigs} contig(s)\t[{conf} confidence, reliable to {rrank}]\n')
    # reference-bias caveat when the dominant organism is not confidently resolved to genus
    if dominant_ranked:
        top_org = dominant_ranked[0][0]
        _, top_rank, top_conf = org_conf.get(top_org, (0, 'unresolved', 'low'))
        if top_conf != 'high':
            out.append(f'\nNote: the dominant organism call is {top_conf} confidence (reliable to '
                     f'{top_rank}). The genus shown is the nearest relative in the reference '
                     f'database; a broader database (UniRef/TrEMBL) may resolve it more finely.\n')
    # foreign insertions ranked by confidence
    foreign = sorted([i for i in summary_insertions if i['foreign']],key=lambda x: x['confidence'],reverse=True)
    out.append(f'\nForeign insertions detected: {len(foreign)}\n')
    for ins in foreign:
        out.append(f"  [{ins['call']}] {ins['ins_name']} in {ins['ins_site']} on {ins['contig']} "
                 f"(confidence {ins['confidence']})\n")
    # unified foreign regions ranked by fused confidence (medium/high only in the summary)
    if emit_foreign_regions:
        out.append(render_foreign_regions_section(summary_foreign_regions))
    return ''.join(out)


#: Opens the summary's foreign-regions section, its last one. `classify` finds
#: it to replace the section after re-scoring the regions.
FOREIGN_REGIONS_SECTION_MARKER = '\nForeign regions (fused, medium+):'


def render_foreign_regions_section(summary_foreign_regions):
    """The run summary's foreign-regions section. Each row is a dict with contig,
    start, end, call, confidence, etypes (list) and donor. Shared by parse and by
    classify, which re-renders it after the nucleotide layer re-scores regions."""
    called = sorted([r for r in summary_foreign_regions if r['call'] in ('high','medium')],
                    key=lambda x: float(x['confidence']), reverse=True)
    out = [f'{FOREIGN_REGIONS_SECTION_MARKER} {len(called)} '
           f'of {len(summary_foreign_regions)} candidate(s)\n']
    for r in called:
        donor = f" donor {r['donor']}" if r['donor'] else ''
        out.append(f"  [{r['call']}] {r['contig']}:{r['start']}-{r['end']} "
                   f"({'+'.join(r['etypes'])}{donor}, confidence {r['confidence']})\n")
    return ''.join(out)


@dataclass
class AssignmentOutputs:
    """Rows for the three per-assignment TSVs, plus the structures the rest of
    the pipeline derives from the same pass."""
    query_columns: list
    query_rows: list
    ins_columns: list
    ins_rows: list
    conflict_columns: list
    conflict_rows: list
    ctg_host_info: dict
    ctg_extent: dict
    genome_family_numBP: dict
    genome_family_lineage: dict
    region_features: list
    summary_organism_numBP: dict
    summary_organism_contigs: dict
    summary_insertions: list
    summary_assignment_confidence: list
    summary_num_conflict_contigs: int


def build_assignment_outputs(ctx, ctgs_organisms_assignments_data, lineages_data,
                            swissprot_data, query_sequences, host_codon_ref,
                            foreign_rank_threshold):
    """Per-contig assignments, identified insertions and organism conflicts.

    Returns the rows for .query.tsv, .ins.tsv and .query_conflicts.tsv together
    with the structures later stages need: per-contig host info and extent, the
    genome-level family roll-up, and the candidate features for the foreign-region
    caller.

    Those structures used to be computed as a SIDE EFFECT of writing the three
    files -- so the region caller could not be reached without producing TSVs, and
    a change to the roll-ups meant re-reading output to see its effect.
    """
    query_rows, ins_rows, conflict_rows = [], [], []
    ## Accumulate stats for the run summary (populated during the writes below)
    summary_organism_numBP = defaultdict(int)    # organism name -> total uniq bp assigned
    summary_organism_contigs = defaultdict(set)  # organism name -> contigs assigned
    summary_num_conflict_contigs = 0
    summary_insertions = []                       # for ranking foreign insertions
    summary_assignment_confidence = []            # (numBP, organism, resolved_rank, confidence) per winner

    # Unified foreign-region caller: candidate features gathered from every signal
    # (insertions, conflict subranges, composition windows, mobility, unassigned
    # stretches), plus per-contig host info used to damp the taxonomy signal.
    region_features = []          # list of feature dicts (see regions.merge_feature_regions)
    ctg_host_info = {}            # contig -> {'family','genus','confidence','lineage','numBP'}
    # genome-level roll-up, for detecting a whole contig that belongs to a different
    # family than the rest of the assembly (a foreign contig -- plasmid / prophage /
    # contaminant -- which has no intra-contig competitor to flag it as a conflict).
    genome_family_numBP = defaultdict(int)   # family -> total assigned bp across all contigs
    genome_family_lineage = {}               # family -> representative root->leaf lineage
    ctg_extent = {}                          # contig -> (min_start, max_end) of assigned ranges


    # write headers
    header = ['query','family','genus','lineage','name','taxid','assignment_iteration','numBP','numBP_uniq','num_uniq_ranges','num_targets','identity_global_median','identity_global_min','identity_global_max','lca','num_tied_candidates','resolved_rank','assignment_confidence']
    query_columns = list(header)

    header = ['ins_name','ins_site','ins_loci_name','ins_loci_coordinates',
              'ins_family','ins_genus','ins_lineage','ins_organism','ins_taxid',
              'target_family','target_genus','target_lineage','target_name','target_taxid','foreign_insertion',
              'divergence_rank','foreign_call',
              'identity_global','alen_AA','alen_nucl',
              'insertion_gc','host_gc','gc_deviation','tetra_zscore',
              'taxonomic_distance','confidence','call','n_signals','evidence','mobility_evidence',
              'flank_direct_repeat','codon_bias']

    ins_columns = list(header)

    header = ['ctg','families_numBPs_uniq','genuses_numBPs_uniq','families_uniqRanges','genuses_uniqRanges']
    conflict_columns = list(header)
    # write data
    for ctg,assignment_data in ctgs_organisms_assignments_data.items():
        # write taxid ctg winners
        families_numBPs_uniq = {} # keep track of which genuses/families were written for contig. If multiple families then write it in separate file
        genuses_numBPs_uniq = {}
        families_numBPs_uniqRanges = {} # keep track of which genuses/families were written for contig. If multiple families then write it in separate file
        genuses_numBPs_uniqRanges = {}
        ctg_host = {'numBP': -1}          # the dominant (host) winner on this contig
        ctg_family_lineage = {}           # family -> a representative root->leaf lineage
        for taxid,winner_data in assignment_data['winners_data'].items():
            # get which iteration this taxid was a winner
            assigned_in_iteration = assignment_data['winners'][taxid]
            # get winner genus/family
            taxid_name = ctx.taxid2organism[taxid]
            family,genus = get_family_genus_from_taxids_input( ctx, taxid, input_is_single=True )
            # get lineage ('' when the genus is a placeholder or, with a taxdump,
            # a rank-resolved name absent from every metadata lineage)
            lineage = lineages_data.get(genus, '')
            # count number of BPs [all mapped and uniqranges], uniqranges, number of swissprots hits, identities of hits
            num_targets = len(winner_data['diamond_idxs'])
            numBP = 0
            idents = []
            for diamond_idx in winner_data['diamond_idxs']:
                diamond_entry = ctx.hits[diamond_idx]
                numBP += diamond_entry['qcoords'][-1]-diamond_entry['qcoords'][0]+1
                idents.append(diamond_entry[ctx.identity_key])
            #idents_sorted = sorted(idents,reverse=True)
            idents_median = round(median(idents),2)
            idents_min = round(min(idents),2)
            idents_max = round(max(idents),2)

            num_uniqRanges = len(winner_data['ranges'][ctg])
            numBP_uniqRanges = global_functions.union_bp(winner_data['ranges'][ctg])
            # LCA over organisms that tie with the winner on identity (taxonomic ambiguity)
            lca_str = ', '.join(winner_data.get('lca_lineage') or []) or 'unresolved'
            num_tied = winner_data.get('num_tied_candidates', 1)
            # reference-bias signalling: the rank the call is reliable to, and a confidence
            resolved_rank = resolve_assignment_rank(ctx, taxid, winner_data.get('tied_taxids'),
                                                    family, genus, winner_data.get('lca_lineage'))
            assign_conf = assignment_confidence(idents_median)
            # track the dominant winner (host) and a representative lineage per family
            winner_lineage = ctx.taxids_sID_entry[taxid]['organism_classification'] if taxid in ctx.taxids_sID_entry else []
            ctg_family_lineage.setdefault(family, winner_lineage)
            # genome-level roll-up (across all contigs)
            genome_family_numBP[family] += numBP_uniqRanges
            genome_family_lineage.setdefault(family, winner_lineage)
            if numBP_uniqRanges > ctg_host['numBP']:
                ctg_host = {'numBP': numBP_uniqRanges, 'family': family, 'genus': genus,
                            'confidence': assign_conf, 'lineage': winner_lineage, 'taxid': taxid}
            # compile writeArr and write
            writeArr = [ ctg,family,genus,lineage,taxid_name,taxid,assigned_in_iteration,numBP,numBP_uniqRanges,num_uniqRanges,num_targets,idents_median,idents_min,idents_max,lca_str,num_tied,resolved_rank,assign_conf ]
            query_rows.append(list(writeArr))
            # track the dominant organism's confidence for the run-summary caveat
            summary_assignment_confidence.append((numBP_uniqRanges, taxid_name, resolved_rank, assign_conf))
            # accumulate organism stats for the run summary
            summary_organism_numBP[taxid_name] += numBP_uniqRanges
            summary_organism_contigs[taxid_name].add(ctg)
            # save numBP/uniqRanges per genus/family
            global_functions.init(families_numBPs_uniqRanges,family,[])
            families_numBPs_uniqRanges[family] += sorted(winner_data['ranges'][ctg],key=lambda x: x[0])
            # union over the accumulated ranges: two assignment iterations can
            # cover overlapping stretches, so adding their totals double-counts
            families_numBPs_uniq[family] = global_functions.union_bp(families_numBPs_uniqRanges[family])

            global_functions.init(genuses_numBPs_uniqRanges,genus,[])
            genuses_numBPs_uniqRanges[genus] += sorted(winner_data['ranges'][ctg],key=lambda x: x[0])
            genuses_numBPs_uniq[genus] = global_functions.union_bp(genuses_numBPs_uniqRanges[genus])
        # remember the host (dominant winner) for the foreign-region caller
        if ctg_host['numBP'] >= 0:
            ctg_host_info[ctg] = ctg_host
        # remember the contig's assigned extent (min..max over every family's ranges),
        # used as the span of a whole-contig foreign feature
        all_ranges = [r for franges in families_numBPs_uniqRanges.values() for r in franges]
        if all_ranges:
            ctg_extent[ctg] = (min(r[0] for r in all_ranges), max(r[-1] for r in all_ranges))
        # a family other than the host on this contig is foreign relative to it:
        # emit each of its winner ranges as a conflict feature (host lineage vs donor)
        host_family = ctg_host.get('family')
        host_lineage = ctg_host.get('lineage') or []
        for fam, franges in families_numBPs_uniqRanges.items():
            if fam == host_family:
                continue
            donor_lineage = ctg_family_lineage.get(fam) or []
            tax_dist = global_functions.taxonomic_distance(host_lineage, donor_lineage) if donor_lineage else None
            # an unresolved family whose lineage does not diverge from the host's
            # (an ancestor, or no lineage at all) is no evidence of a second
            # organism: skip it rather than emit a "conflict" with the host
            if tax_dist is None and not families_differ(fam, host_family):
                continue
            for rangee in franges:
                region_features.append({'contig': ctg, 'start': rangee[0], 'end': rangee[-1],
                                        'etype': 'conflict', 'tax_distance': tax_dist,
                                        'donor_org': fam, 'donor_family': fam})
        # check if there was organism-conflicts on ctg, and if so then write
        if len(genuses_numBPs_uniq) > 1 or len(families_numBPs_uniq) > 1:
            summary_num_conflict_contigs += 1
            # format family
            family_numBP_arr = []
            family_ranges_arr = []
            for family,numBPs_uniq in sorted(families_numBPs_uniq.items(),key=lambda x: x[1], reverse=True):
                family_numBP_arr.append(family+': '+str(numBPs_uniq))
                family_ranges_arr.append(family+': '+str(';'.join(['-'.join(map(str,uniqRange)) for uniqRange in families_numBPs_uniqRanges[family]])))
            # format genus
            genus_numBP_arr = []
            genus_ranges_arr = []
            for genus,numBPs_uniq in sorted(genuses_numBPs_uniq.items(),key=lambda x: x[1], reverse=True):
                genus_numBP_arr.append(genus+': '+str(numBPs_uniq))
                genus_ranges_arr.append(genus+': '+str(';'.join(['-'.join(map(str,uniqRange)) for uniqRange in genuses_numBPs_uniqRanges[genus]])))
            # compile writeArr and write
            writeArr = [ctg]

            writeArr.append(', '.join(family_numBP_arr))
            writeArr.append(', '.join(genus_numBP_arr))

            writeArr.append(', '.join(family_ranges_arr))
            writeArr.append(', '.join(genus_ranges_arr))

            conflict_rows.append(list(writeArr))
        # write insertions
        if 'INS_large_identified' in assignment_data and assignment_data['INS_large_identified']:
            for INS in assignment_data['INS_large_identified']:
                #
                called_within = INS['called_within']
                called_within_entry = ctx.hits[called_within]
                called_from = INS['called_from']
                called_from_entry = ctx.hits[called_from]
                insertion_name = INS['insertion']
                insertion_site_name = called_within_entry['sID']
                ins_taxid = called_from_entry['taxid']
                ins_taxid_name = ctx.taxid2organism[ins_taxid]
                target_taxid = called_within_entry['taxid']
                target_taxid_name = ctx.taxid2organism[target_taxid]
                # get INS genus/family/lineage
                ins_family,ins_genus = get_family_genus_from_taxids_input( ctx, called_from_entry['taxid'], input_is_single=True )
                ins_lineage = lineages_data.get(ins_genus, '')
                # get target genus/family/lineage
                target_family,target_genus = get_family_genus_from_taxids_input( ctx, called_within_entry['taxid'], input_is_single=True )
                target_lineage = lineages_data.get(target_genus, '')
                # add a check if insertion and target have same family ("foreign insertion")
                # Default: positional family mismatch. With a taxdump, grade by how far the
                # donor and host diverge and call foreign at/above --foreign_rank_threshold.
                divergence_rank = ''
                ins_lineage_list = ctx.taxids_sID_entry[ins_taxid]['organism_classification']
                target_lineage_list = ctx.taxids_sID_entry[target_taxid]['organism_classification']
                if ctx.taxonomy_db is not None:
                    div = ctx.taxonomy_db.divergence_rank(ins_taxid, target_taxid)
                    divergence_rank = div if div is not None else ''
                    if div is not None:
                        ins_and_target_different_family = taxonomy_module.rank_at_least_as_coarse(div, foreign_rank_threshold)
                    else:
                        # taxid absent from the taxdump: fail OPEN to the positional
                        # family comparison rather than silently calling it native,
                        # so adding a taxdump never reduces sensitivity.
                        ins_and_target_different_family = families_differ(
                            ins_family, target_family, ins_lineage_list, target_lineage_list)
                else:
                    ins_and_target_different_family = families_differ(
                        ins_family, target_family, ins_lineage_list, target_lineage_list)
                #
                qname = INS['insertion_data']['qname'] # query name of insertion loci
                # drift-free query span of the inserted ELEMENT. The donor HSP's own
                # qcoords describe where the donor protein aligned, not the element
                # boundaries -- using them put the TSD/codon-bias windows and every
                # reported coordinate on the donor gene instead of the insert.
                qcoords = INS['qspan']
                qcoords_format = '-'.join(map(str,qcoords))
                ident = round(INS['insertion_data'][ctx.identity_key],2)
                alen_AA = INS['insertion_data']['alen']
                alen_nucl = alen_AA*3
                # compile writeArr and write
                ins_gc = INS.get('insertion_gc','')
                host_gc = INS.get('host_gc','')
                gc_dev = INS.get('gc_deviation','')
                tetra_z = INS.get('tetra_zscore', None)
                # confidence score combining taxonomy, composition and identification quality
                tax_distance = global_functions.taxonomic_distance(target_lineage_list, ins_lineage_list)
                ins_coverage = INS['insertion_data'].get('r_aln_frac', None)
                ins_identity = INS.get('insertion_ident', ident)
                gc_dev_for_score = gc_dev if gc_dev != '' else None
                confidence, call, n_signals, evidence = global_functions.insertion_confidence(
                    ins_identity, ins_coverage, gc_dev_for_score, tetra_z, tax_distance)
                # mobility-element corroboration (IslandPath-DIMOB / GIHunter signal):
                # is the inserted protein itself HGT machinery (integrase/transposase/
                # recombinase/phage/conjugation)? Such an insert is the classic genomic
                # island even when it stays within the host family.
                mobility = global_functions.mobility_evidence(
                    swissprot_data.get(insertion_name, {}).get('description', ''))
                # graded foreign tier: "foreign" when rank-foreign; "suspect" when within the
                # threshold but compositionally anomalous OR carrying mobility machinery, with a
                # confident identification; otherwise "native".
                suspect_gc = global_functions.STAT_PARAMS['gc_deviation_suspect']
                gc_anomalous = gc_dev_for_score is not None and abs(gc_dev_for_score) >= suspect_gc
                if ins_and_target_different_family:
                    foreign_call = 'foreign'
                elif call in ('high', 'medium') and (gc_anomalous or mobility):
                    foreign_call = 'suspect'
                else:
                    foreign_call = 'native'
                tetra_out = tetra_z if tetra_z is not None else ''
                # target-site duplication: a direct repeat flanking the inserted element
                # is a hallmark of transposon/IS-element integration. The length is
                # reported as is; only a repeat of at least `tsd_min_length` bp reaches
                # the region caller as evidence (short repeats are common by chance).
                tsd = ''
                if query_sequences and qname in query_sequences and qcoords:
                    tsd = global_functions.flanking_direct_repeat(
                        query_sequences[qname], qcoords[0], qcoords[-1])
                # codon-usage bias of the inserted (coding) element vs the host genome's
                # codon usage -- a horizontally-transferred gene often keeps its donor's
                # codon preference. Reporting-only (needs --query and the donor frame).
                codon_bias = ''
                if host_codon_ref and query_sequences and qname in query_sequences and qcoords:
                    ins_sub = query_sequences[qname][qcoords[0] - 1:qcoords[-1]]
                    if INS['insertion_data'].get('strand') == '-':
                        ins_sub = global_functions.revcomp(ins_sub)
                    cb = global_functions.codon_usage_distance(
                        global_functions.codon_counts(ins_sub), host_codon_ref)
                    codon_bias = cb if cb is not None else ''
                writeArr = [ insertion_name,insertion_site_name,qname,qcoords_format,
                            ins_family,ins_genus,ins_lineage,ins_taxid_name,ins_taxid,
                            target_family,target_genus,target_lineage,target_taxid_name,target_taxid,
                            ins_and_target_different_family,divergence_rank,foreign_call,
                            ident,alen_AA,alen_nucl,
                            ins_gc,host_gc,gc_dev,tetra_out,
                            tax_distance if tax_distance is not None else '',
                            confidence,call,n_signals,evidence,mobility,tsd,codon_bias ]

                ins_rows.append(list(writeArr))
                # accumulate for run-summary insertion ranking
                summary_insertions.append({'contig':qname,'ins_name':insertion_name,'ins_site':insertion_site_name,
                                           'coords':(qcoords[0],qcoords[-1]),
                                           'confidence':confidence,'call':call,'foreign':ins_and_target_different_family,
                                           'mobility':mobility})
                # feed the unified foreign-region caller (foreign or suspect inserts)
                if foreign_call in ('foreign', 'suspect'):
                    region_features.append({'contig':qname,'start':qcoords[0],'end':qcoords[-1],
                                            'etype':'insertion','tax_distance':tax_distance,
                                            'donor_org':ins_taxid_name,'donor_family':ins_family,
                                            'tetra_z':tetra_z,'mobility':mobility,
                                            'tsd':global_functions.tsd_supported(tsd),
                                            'ins_name':insertion_name})
    return AssignmentOutputs(
        query_columns=query_columns, query_rows=query_rows,
        ins_columns=ins_columns, ins_rows=ins_rows,
        conflict_columns=conflict_columns, conflict_rows=conflict_rows,
        ctg_host_info=ctg_host_info, ctg_extent=ctg_extent,
        genome_family_numBP=genome_family_numBP,
        genome_family_lineage=genome_family_lineage,
        region_features=region_features,
        summary_organism_numBP=summary_organism_numBP,
        summary_organism_contigs=summary_organism_contigs,
        summary_insertions=summary_insertions,
        summary_assignment_confidence=summary_assignment_confidence,
        summary_num_conflict_contigs=summary_num_conflict_contigs)


@dataclass(frozen=True)
class CallCounts:
    """How many INS/DEL calls were made, by class."""
    small_dels: int
    large_dels: int
    small_ins: int
    large_ins: int
    large_ins_identified: int


def detect_insertions_deletions(ctx, ctgs_organisms_assignments_data,
                                swissprot_data, query_sequences,
                                ctg_coord_index, ctg_coord_starts,
                                ctg_coord_max_end, min_ins_del_size):
    """Scan each winner's alignments for insertions and deletions.

    The scientific core. For every winning organism on a contig it walks the
    gapped alignments, classifies each gap as a short or large insertion or
    deletion by its drift-free content length, and for large insertions searches
    the contig's other alignments for the donor protein -- scoring candidates by
    identity within the inserted window and recording GC, tetranucleotide, TSD
    and codon-usage signals.

    Mutates ctgs_organisms_assignments_data in place (adding INS_short, INS_large,
    INS_large_identified, DEL_short, DEL_large per contig) and returns the call
    counts. Extraction only: no algorithmic change, and the golden outputs are
    byte-identical across it.
    """
    large_INS_DEL_threshold = min_ins_del_size
    num_small_dels_called = 0
    num_large_dels_called = 0
    num_small_ins_called = 0
    num_large_ins_called = 0
    num_large_ins_called_identified = 0

    # counts only: these were lists of "ctg||enum" strings whose sole consumers
    # were len(). The enum restarted per organism iteration, so the strings were
    # not even unique -- they identified nothing they claimed to.

    ## Function to call INS/DEL given alignment between two sequences (now in global_functions for testability)
    get_seq2_content_ranges_in_seq1_gaps = global_functions.get_seq2_content_ranges_in_seq1_gaps

    for assignment_data in ctgs_organisms_assignments_data.values():
        ##
        ## Init placeholders for INS/DEL calls
        assignment_data['INS_short'] = []
        assignment_data['DEL_short'] = []
        assignment_data['DEL_large'] = []
        assignment_data['INS_large'] = []
        assignment_data['INS_large_identified'] = []

        ## Run (1)
        for _iteration,organism in assignment_data['iterations_organisms'].items():
            # get data for organism at this iteration
            organism_winner_data = assignment_data['winners_data'][organism]
            ## Traverse diamond idxs of the winner and check if there are insertions/deletions. For large insertions, check if there is inserted proteins.
            DEL_short = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
            DEL_large = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
            INS_short = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
            INS_large = [] # for insertions where the inserted sequence was not mapped to a protein, array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx}
            INS_large_identified = [] # array of dicts: {'qcoords':[qstart,qend],'called_within':diamond_idx,'called_from':diamond_idx2,'insertion_data':<data>}
            # sorted so insertion/deletion detection order (and thus output order) is
            # deterministic; diamond_idxs is a set whose iteration order varies
            for diamond_idx in sorted(organism_winner_data['diamond_idxs']):
                # get diamond entry
                diamond_entry = ctx.hits[diamond_idx]
                # get rseq/qseq
                rseq = diamond_entry['rseq']
                qseq = diamond_entry['qseq']
                # get insertions in this alignment
                # insertions: seq2 is the query -> content coords in query nt (step 3),
                # based at the query HSP start.
                ins_ranges = get_seq2_content_ranges_in_seq1_gaps(rseq,qseq,msa_base_coord=diamond_entry['qcoords'][0],seq1_base_coord=diamond_entry['qcoords'][0],seq2_base_coord=diamond_entry['qcoords'][0],seq2_step=3)
                # deletions: seq2 is the reference -> content coords in reference AA (step 1),
                # based at the reference HSP start.
                del_ranges = get_seq2_content_ranges_in_seq1_gaps(qseq,rseq,msa_base_coord=diamond_entry['rcoords'][0],seq1_base_coord=diamond_entry['rcoords'][0],seq2_base_coord=diamond_entry['rcoords'][0],seq2_step=1)
                ## Group deletions as "small" or "large". Size is the drift-free content
                ## length converted to nt (the reference side of a deletion advances in
                ## AA, so *3); --min_ins_del_size is documented in bp. The MSA-column
                ## span used previously mixed units and drifted through upstream gaps.
                large_dels = []
                short_dels = []
                for del_range in del_ranges:
                    del_len_nt = (del_range[1]['content_end'] - del_range[1]['content_start'] + 1) * 3
                    if del_len_nt >= large_INS_DEL_threshold:
                        large_dels.append(del_range)
                    else:
                        short_dels.append(del_range)
                ## Check insertions, group as "small" or "large. For large insertions, check if there is diamond mappings that match the insertion coordinates
                # sort inses (size = drift-free content length of the inserted query span, in nt)
                large_inses = []
                short_inses = []
                for ins_range in ins_ranges:
                    ins_len_nt = ins_range[1]['content_end'] - ins_range[1]['content_start'] + 1
                    if ins_len_nt >= large_INS_DEL_threshold:
                        large_inses.append(ins_range)
                    else:
                        short_inses.append(ins_range)
                # check large inses for inserted sequence match to protein
                ins_protein_completeness_threshold_frac = 0.7 # ignore proteins that are too large to be inserted fully (i.e. if set to 0.7, it will consider all proteins that can fit with >70% of their sequence)
                ins_ranges_insertions = {} # ins_range enum -> best candidate insertion
                # get coordinate index for this contig (for fast overlap lookup)
                ctg_qname = diamond_entry['qname']
                coord_index = ctg_coord_index.get(ctg_qname, [])
                coord_starts = ctg_coord_starts.get(ctg_qname, [])
                coord_max_end = ctg_coord_max_end.get(ctg_qname, [])
                for ins_range_enum,ins_range in enumerate(large_inses):
                    # Spatial filter uses the insertion's drift-free QUERY span (the
                    # content coordinates). The MSA-column frame (ins_range[0]..[-1])
                    # shifts 3 nt per upstream query gap in this HSP, and the
                    # reference-side seq1_start/seq1_end collapse to the insertion
                    # START point (the reference does not advance through the gap) --
                    # so neither of those frames can be used here.
                    ins_qstart = ins_range[1]['content_start']
                    ins_qend = ins_range[1]['content_end']
                    ins_len = ins_qend - ins_qstart + 1
                    if ins_len <= 0: continue
                    # candidates are the hits that can overlap [ins_qstart, ins_qend].
                    # bisect bounds the right side; the left side is bounded by the
                    # running max end -- scanning backwards, once no earlier entry
                    # reaches ins_qstart, none of the remaining ones can either.
                    right_bound = bisect_right(coord_starts, ins_qend)
                    best_insertion_candidate = None
                    best_insertion_candidate_ident = None
                    best_insertion_candidate_key = None
                    for ci in range(right_bound - 1, -1, -1):
                        if coord_max_end[ci] < ins_qstart:
                            break
                        cand_qstart, cand_qend, diamond_idx2 = coord_index[ci]
                        # skip the host alignment we are calling the insertion within: it spans the
                        # gap with reference gaps, so it would be a spurious 0%-identity "self" match
                        if diamond_idx2 == diamond_idx: continue
                        # skip if candidate ends before insertion starts (no overlap)
                        if cand_qend < ins_qstart: continue
                        diamond_entry2 = ctx.hits[diamond_idx2]
                        # skip the diamond_entry2 if the inserted size deviates too much from the protein size
                        diamond_entry2_swissprot = swissprot_data[diamond_entry2['sID']]
                        diamond_entry2_rlen = diamond_entry2_swissprot['sequence_length']*3
                        if diamond_entry2_rlen < ins_len*ins_protein_completeness_threshold_frac: continue
                        # compute overlap
                        ins_candidate_numBP_ovlp = global_functions.getRangeOvlp([ins_qstart,ins_qend],diamond_entry2['qcoords'])
                        if ins_candidate_numBP_ovlp < 0: continue
                        # compute identity within the insertion window, walking the
                        # candidate alignment with a drift-free query position (the
                        # position advances only on non-gap query columns)
                        qseq2 = diamond_entry2['qseq']
                        rseq2 = diamond_entry2['rseq']
                        qstart2 = diamond_entry2['qcoords'][0]
                        diamond_entry2_ins_numBP_match = 0
                        for qpos, rnucl, qnucl in global_functions.iter_query_positions(qseq2, rseq2, qstart2, step=3):
                            if qpos > ins_qend: break # early exit: past insertion end
                            if qpos < ins_qstart: continue # before insertion start
                            if rnucl != '-' and rnucl == qnucl:
                                diamond_entry2_ins_numBP_match += 3
                        # identity within the insertion window, as a percentage (capped:
                        # the per-codon counting can overshoot the window edge by <3 nt)
                        diamond_entry2_ins_ident = min(100.0, (diamond_entry2_ins_numBP_match / ins_len) * 100)
                        # a candidate with no matching bases in the insertion window is not an
                        # identification (guards against spurious 0%-identity calls)
                        if diamond_entry2_ins_numBP_match == 0: continue
                        # Keep the candidate with the highest within-window identity.
                        # (Both sides are percentages: a prior version compared a fraction
                        # against a percentage, so the first candidate always won and the
                        # true donor could be missed.)
                        #
                        # Ties are broken deterministically -- higher bitscore, then the
                        # lexicographically smaller subject ID -- rather than by whichever
                        # candidate the scan happened to reach first. Two strains of the
                        # same protein routinely tie at 100% within the window, and with a
                        # first-wins rule the reported donor flipped whenever the iteration
                        # order changed, which is invisible in synthetic fixtures.
                        cand_key = (diamond_entry2_ins_ident, diamond_entry2['bitscore'])
                        if (best_insertion_candidate is None
                                or cand_key > best_insertion_candidate_key
                                or (cand_key == best_insertion_candidate_key
                                    and diamond_entry2['sID'] < best_insertion_candidate['sID'])):
                            best_insertion_candidate = diamond_entry2
                            best_insertion_candidate_key = cand_key
                            best_insertion_candidate_ident = diamond_entry2_ins_ident
                    # save to outer
                    if best_insertion_candidate:
                        ins_ranges_insertions[ins_range_enum] = {'winner':best_insertion_candidate,'ident':best_insertion_candidate_ident}
                ## Save to outer
                # save short deletions ('len' is the deleted reference span in amino acids)
                for del_range  in short_dels:
                    tmp_save = {'rcoords':del_range,'len':del_range[1]['content_end']-del_range[1]['content_start']+1,'called_within':diamond_idx}
                    DEL_short.append(tmp_save)
                # save large deletions
                for del_range  in large_dels:
                    tmp_save = {'rcoords':del_range,'len':del_range[1]['content_end']-del_range[1]['content_start']+1,'called_within':diamond_idx}
                    DEL_large.append(tmp_save)
                # save short insertions ('len' is the inserted query span in nt, not the
                # reference-side collapse which is always ~1)
                for short_ins in short_inses:
                    tmp_save = {'qcoords':short_ins,
                                'qspan':(short_ins[1]['content_start'],short_ins[1]['content_end']),
                                'len':short_ins[1]['content_end']-short_ins[1]['content_start']+1,'called_within':diamond_idx}
                    INS_short.append(tmp_save)
                # save large insertions. 'qspan' is the drift-free query span of the
                # inserted element (content coordinates) -- the single source of truth
                # for every downstream coordinate report; 'qcoords' keeps the raw
                # MSA-frame range for the gap-calling internals only.
                for ins_range_enum,ins_range in enumerate(large_inses):
                    tmp_save = {'qcoords':ins_range,
                                'qspan':(ins_range[1]['content_start'],ins_range[1]['content_end']),
                                'len':ins_range[1]['content_end']-ins_range[1]['content_start']+1,'called_within':diamond_idx}
                    # compute compositional signals (GC + tetranucleotide deviation) if query FASTA available.
                    # The insertion's query span is ins_range[0]..ins_range[-1] (MSA-derived); the reference-side
                    # seq1_start/seq1_end collapse to a point for an insertion, so they cannot be used here.
                    if query_sequences:
                        qname = diamond_entry['qname']
                        # drift-free query span of the insert (not the MSA-column frame,
                        # which shifts by 3 nt per upstream query gap in this HSP)
                        ins_qstart = ins_range[1]['content_start']
                        ins_qend = ins_range[1]['content_end']
                        if qname in query_sequences and 0 < ins_qstart <= ins_qend <= len(query_sequences[qname]):
                            contig_seq = str(query_sequences[qname])
                            ins_seq = contig_seq[ins_qstart-1:ins_qend]
                            # leave-one-out host: the contig WITHOUT the insert. With
                            # the insert left in, it shaped its own background (the
                            # host GC, the host tetranucleotide profile and the chunk
                            # null all contained it), which deflated the signal most
                            # on short contigs and large islands -- a 5 kb insert in
                            # a 200 kb contig scored z 0.07 against itself and 0.52
                            # against the rest of the contig. Same principle as the
                            # leave-one-out z of the composition scan.
                            host_seq = contig_seq[:ins_qstart-1] + contig_seq[ins_qend:]
                            tmp_save['host_gc'] = global_functions.gc_content(host_seq)
                            # an insert with no unambiguous base (an assembly gap) has no GC
                            # content; leaving the signal absent drops it from the confidence
                            # blend instead of scoring 0 - host_gc as a large deviation. Nor
                            # is there a host GC worth comparing with when the rest of the
                            # contig is only a short flank: 80 bp of host gave |deviation| >= 0.10
                            # on 7.8% of native inserts, enough for a spurious "suspect" call
                            host_ok = (global_functions.unambiguous_length(host_seq)
                                       >= global_functions.STAT_PARAMS['gc_min_host_length'])
                            if host_ok and global_functions.unambiguous_length(ins_seq) > 0:
                                tmp_save['insertion_gc'] = global_functions.gc_content(ins_seq)
                                tmp_save['gc_deviation'] = round(tmp_save['insertion_gc'] - tmp_save['host_gc'], 4)
                            # tetranucleotide-usage-deviation z of the insert vs the host's own
                            # variability; None when the insert is too short to trust (length gate)
                            tmp_save['tetra_zscore'] = global_functions.tetranucleotide_zscore(ins_seq, host_seq)
                    # if there was no info about what was inserted, then save it and move on
                    if not ins_range_enum in ins_ranges_insertions:
                        INS_large.append(tmp_save)
                    # check if there is data about what was inserted
                    if ins_range_enum in ins_ranges_insertions:
                        tmp_save['called_from'] = ins_ranges_insertions[ins_range_enum]['winner']['idx']
                        tmp_save['insertion'] = ins_ranges_insertions[ins_range_enum]['winner']['sID']
                        tmp_save['insertion_data'] = ins_ranges_insertions[ins_range_enum]['winner']
                        tmp_save['insertion_ident'] = ins_ranges_insertions[ins_range_enum]['ident']
                        INS_large_identified.append(tmp_save)
            ## Save to outer
            assignment_data['INS_short'] += INS_short
            assignment_data['DEL_short'] += DEL_short
            assignment_data['DEL_large'] += DEL_large
            assignment_data['INS_large'] += INS_large
            assignment_data['INS_large_identified'] += INS_large_identified
            ## Save some INFO
            num_small_dels_called += len(DEL_short)
            num_large_dels_called += len(DEL_large)
            num_small_ins_called += len(INS_short)
            num_large_ins_called += len(INS_large)
            num_large_ins_called_identified += len(INS_large_identified)
    return CallCounts(small_dels=num_small_dels_called,
                      large_dels=num_large_dels_called,
                      small_ins=num_small_ins_called,
                      large_ins=num_large_ins_called,
                      large_ins_identified=num_large_ins_called_identified)


class WorkersInterrupted(KeyboardInterrupt):
    """Ctrl-C arrived while the worker pool was running; the pool is already torn down."""


@dataclass(frozen=True)
class CompositionSettings:
    """The --composition_* options, as one bundle for the scan stage."""
    window: int
    step: int
    fdr: float
    zthreshold: float
    background: str
    local_span: int
    informative: bool
    score: str


def validate_inputs(swissprot_db_file, diamond_file_path, output_path, taxdump_dir,
                    extra_metadata=()):
    """Check the input paths and create the output directory. Returns an error
    message, or None when everything is in place. The output directory is created
    (and thereby checked for writability) up front, so an unwritable path fails now
    rather than after the whole analysis has run."""
    if taxdump_dir is not None and not os.path.isdir(taxdump_dir):
        return f'Could not locate taxdump directory at path {taxdump_dir}'
    if not os.path.exists(swissprot_db_file):
        return f'Could not locate database file at path {swissprot_db_file}'
    for path in extra_metadata or ():
        if not os.path.exists(path):
            return f'Could not locate extra metadata file at path {path}'
    if not os.path.exists(diamond_file_path):
        return f'Could not locate diamond alignment file at path {diamond_file_path}'
    try:
        os.makedirs(output_path, exist_ok=True)
    except OSError as exc:
        return f'Could not create output directory {output_path}: {exc}'
    return None


def remove_stale_outputs(out, writes):
    """Remove this basename's optional outputs that the current run will not
    write. Left in place, a file from an earlier run into the same folder was read
    as current by report and classify -- the old foreign regions shown next to a
    new .ins.tsv that has none. `out(suffix)` builds the path; `writes` maps each
    optional suffix to whether this run produces it. Returns the removed paths."""
    removed = []
    for suffix, will_write in writes.items():
        path = out(suffix)
        if not will_write and os.path.exists(path):
            os.remove(path)
            removed.append(path)
            print(f'Removed {os.path.basename(path)} from an earlier run (this run does not produce it)')
    return removed


def load_taxonomy(taxdump_dir):
    """Optional NCBI taxonomy for rank-aware family/genus and graded foreign calls."""
    if taxdump_dir is None:
        return None
    print(f'Loading NCBI taxonomy from {taxdump_dir} ...')
    taxonomy_db = taxonomy_module.Taxonomy.load(taxdump_dir)
    print(f'... done! Loaded {len(taxonomy_db.parent)} taxa')
    return taxonomy_db


class QueryFastaError(Exception):
    """The --query FASTA exists but cannot be read (binary, truncated or corrupt)."""


def load_query_sequences(fasta_query_file):
    """The query FASTA (optional): contig -> sequence, for the GC/composition signals.

    Raises QueryFastaError when the file exists but cannot be read."""
    query_sequences = {}
    if not fasta_query_file:
        return query_sequences
    if not os.path.exists(fasta_query_file):
        print(f'WARNING: Could not locate query FASTA file at path: {fasta_query_file}')
        print('GC content analysis will be skipped')
        return query_sequences
    print('Loading query FASTA for GC content analysis...',flush=True)
    num_dup_query_ids = 0
    try:
        for record in global_functions.iter_fasta_records(fasta_query_file):
            if record.id in query_sequences:
                num_dup_query_ids += 1
            query_sequences[record.id] = record.seq
    except (ValueError, EOFError, zlib.error, OSError) as exc:   # ValueError: not FASTA, or undecodable
        raise QueryFastaError(f'{fasta_query_file} could not be read as a FASTA file '
                              f'({type(exc).__name__}: {exc}); is it the assembly, and is it complete?') from exc
    if num_dup_query_ids:
        print(f'WARNING: {num_dup_query_ids} duplicate sequence ID(s) in the query FASTA; '
              'only the last occurrence of each is used')
    if not query_sequences:
        print(f'WARNING: no sequences were found in the query FASTA {fasta_query_file} '
              '(is it a FASTA file?); GC and composition signals will be skipped')
    else:
        print(f'Loaded {len(query_sequences)} sequences from query FASTA')
    return query_sequences


def query_alignment_mismatch(alignment_contigs, query_sequences, max_listed=5):
    """A warning when the contigs in the alignment are not (all) in the query FASTA, else
    None. A --query that is not the file the alignment was made from silently drops the
    GC/composition signals for the unmatched contigs."""
    if not query_sequences or not alignment_contigs:
        return None
    missing = sorted(set(alignment_contigs) - set(query_sequences))
    if not missing:
        return None
    if len(missing) == len(set(alignment_contigs)):
        return (f'none of the {len(missing)} contig(s) in the alignment are in the --query FASTA '
                f'(e.g. {", ".join(map(repr, missing[:max_listed]))}); is --query the assembly the '
                'alignment was made from? Composition signals for the insertions will be missing')
    return (f'{len(missing)} of {len(set(alignment_contigs))} contig(s) in the alignment are not in the '
            f'--query FASTA (e.g. {", ".join(map(repr, missing[:max_listed]))}); GC and composition '
            'signals are skipped for them')


def assign_contigs(ctx, ctg_diamond_idxs, num_threads):
    """Per-contig organism assignment, in parallel when asked. Returns the
    assignments (in input contig order, whatever the worker count) and the
    execution mode recorded in run_info.

    fork is preferred where it is safe: workers inherit the large shared lookups
    via copy-on-write, so the context costs nothing to hand over. It is the
    default on Linux, absent on Windows, and unsafe on macOS -- forking after
    BioPython/sqlite have initialised Objective-C / Foundation state deadlocks,
    which is why Python itself defaults macOS to spawn.

    macOS used to fall back to sequential because spawn workers could not see
    parse's module globals. Those globals are gone: the worker receives an
    explicit ParseContext, which pickles (52.7 MB on the Francisella benchmark
    case, 0.3 s), so spawn now works and macOS gets its threads back."""
    mp_context = None
    start_method = None
    if num_threads > 1:
        try:
            if sys.platform == 'darwin':
                start_method = 'spawn'
            else:
                start_method = 'fork'
            mp_context = multiprocessing.get_context(start_method)
        except ValueError:
            print('[WARNING] multiprocessing is unavailable on this platform; '
                  'running per-contig analysis sequentially (--threads ignored)')
            mp_context, start_method = None, None

    assignments = {}
    if mp_context is None:
        # Sequential (default, no overhead)
        for ctg,diamond_idxs in ctg_diamond_idxs.items():
            _, data = _assign_winners_guarded(ctx, ctg, diamond_idxs)
            assignments[ctg] = data
        return assignments, 'sequential'

    try:
        with mp_context.Pool(processes=num_threads,
                             initializer=_init_worker, initargs=(ctx,)) as pool:
            results = pool.imap_unordered(_assign_winners_task,
                                          ((c, idxs) for c, idxs in ctg_diamond_idxs.items()),
                                          chunksize=1)
            completed = {ctg: data for ctg, data in results}
    except KeyboardInterrupt:
        # the `with` block has already terminated the workers; say so and let
        # main exit with the conventional SIGINT status instead of a traceback
        print('\nInterrupted; worker processes terminated. No output written.',
              file=sys.stderr)
        raise WorkersInterrupted() from None
    # imap_unordered yields in COMPLETION order, but every downstream writer
    # iterates this dict and Python preserves insertion order -- so inserting
    # as results arrived made .ins.tsv and .summary.txt come out in a
    # different (and scheduling-dependent) contig order than --threads 1.
    # Re-insert in the input order to keep output independent of worker count.
    for ctg in ctg_diamond_idxs:
        assignments[ctg] = completed[ctg]
    return assignments, f'{start_method} x{num_threads}'


def drop_gapped_sequences(diamond_idx_hits):
    """Free the gapped alignment strings; they are not needed after insertion detection."""
    for _entry in diamond_idx_hits.values():
        _entry.pop('rseq', None)
        _entry.pop('qseq', None)


def print_identified_insertions(ctgs_organisms_assignments_data, counts):
    """The terminal report of large identified insertions and the call counts."""
    print('########## LARGE INSES FOUND AND IDENTIFIED:')
    for ctg,assignment_data in ctgs_organisms_assignments_data.items():
        # skip ctg if it did not have LARGE ins that was identified
        CK = 'INS_large_identified'
        if not CK in assignment_data: continue
        INS_large_identified = assignment_data['INS_large_identified']
        if not INS_large_identified: continue

        # print found INSes
        for INS in INS_large_identified:
            print(f"ctg={ctg}\t name={INS['insertion']}\t start,end={INS['qspan'][0]},{INS['qspan'][-1]}\t foreign_organism={INS['insertion_data']['organism']}\t ident={INS['insertion_data']['perc_ident']}")
    print('###########################################')

    # Print some stats
    print('Number of calls:')
    print('Short deletions:                         '+str(counts.small_dels))
    print('Large deletions:                         '+str(counts.large_dels))
    print('Short insertions:                        '+str(counts.small_ins))
    print('Large insertions:                        '+str(counts.large_ins))
    print('Large insertions (identified sequence):  '+str(counts.large_ins_identified))


def write_calls_overview(path, counts):
    with global_functions.atomic_write(path) as nf:
        writeArr = []
        writeArr.append('Number of calls:')
        writeArr.append('Short deletions:\t'+str(counts.small_dels))
        writeArr.append('Large deletions:\t'+str(counts.large_dels))
        writeArr.append('Short insertions:\t'+str(counts.small_ins))
        writeArr.append('Large insertions:\t'+str(counts.large_ins))
        writeArr.append('Large insertions (identified sequence):\t'+str(counts.large_ins_identified))

        nf.write('\n'.join(map(str,writeArr))+'\n')


def write_ins_regions(path, ctgs_organisms_assignments_data):
    """Unidentified large-insertion regions (ROIs for the two-pass "screen" workflow)."""
    with global_functions.atomic_write(path) as nf_regions:
        nf_regions.write('\t'.join(['contig','start','end'])+'\n')
        for ctg,assignment_data in ctgs_organisms_assignments_data.items():
            # one row per distinct span: each host HSP that spans the same insert
            # (two database entries for the host protein) reports it again, and
            # screen re-aligned and appended every copy
            seen = set()
            for INS in assignment_data.get('INS_large',[]):
                # drift-free element span: screen's sensitive pass extracts exactly
                # this region, so an MSA-frame offset here would compound through
                # the second alignment's coordinate remap
                qspan = (INS['qspan'][0], INS['qspan'][-1])
                if qspan in seen:
                    continue
                seen.add(qspan)
                nf_regions.write('\t'.join(map(str,[ctg,qspan[0],qspan[1]]))+'\n')


def build_host_codon_reference(diamond_idx_hits, query_sequences):
    """Genome-wide coding codon-usage reference (host): accumulate codons from the
    aligned (protein-coding) query regions, strand-corrected, up to a cap so the
    cost is bounded regardless of alignment size. The genome is overwhelmingly
    host, so this is the host codon profile against which a foreign insertion's
    codon usage is compared."""
    host_codon_ref = {}
    if not query_sequences:
        return host_codon_ref
    CODON_REF_CAP = 200000
    ref_total = 0
    # coordinate order, not the alignment file's row order (which DIAMOND does not
    # fix between runs): once the cap is reached the sample must be the same
    for _idx in sorted(diamond_idx_hits, key=lambda i: (
            diamond_idx_hits[i]['qname'], diamond_idx_hits[i]['qcoords'][0],
            diamond_idx_hits[i]['qcoords'][-1], str(diamond_idx_hits[i].get('rname', '')), str(i))):
        if ref_total >= CODON_REF_CAP:
            break
        _e = diamond_idx_hits[_idx]
        _qn = _e['qname']
        if _qn not in query_sequences:
            continue
        _sub = query_sequences[_qn][_e['qcoords'][0] - 1:_e['qcoords'][-1]]
        if _e['strand'] == '-':
            _sub = global_functions.revcomp(_sub)
        for _c, _n in global_functions.codon_counts(_sub).items():
            host_codon_ref[_c] = host_codon_ref.get(_c, 0) + _n
            ref_total += _n
    return host_codon_ref


def write_tsv(path, columns, rows):
    with global_functions.atomic_write(path) as _fo:
        _fo.write('\t'.join(map(str, columns))+'\n')
        for _row in rows:
            _fo.write('\t'.join(map(str, _row))+'\n')


def run_composition_scan(path, output_basename, query_sequences, diamond_idx_hits,
                         swissprot_data, summary_insertions, region_features, settings):
    """Standalone compositional anomaly scan (independent of protein hits). Writes
    the .composition.tsv and appends the anomalous windows and the mobility-gene
    hits to region_features."""
    print('Running compositional anomaly scan...',flush=True)
    # foreign insertion loci per contig, for cross-referencing protein signal
    foreign_loci = {}
    mobility_loci = {}   # loci carrying HGT machinery (integrase/transposase/...)
    for ins in summary_insertions:
        if ins['foreign']:
            foreign_loci.setdefault(ins['contig'], []).append(ins['coords'])
        if ins.get('mobility'):
            mobility_loci.setdefault(ins['contig'], []).append(ins['coords'])
    # mobility-gene PROTEIN HITS (not only identified insertions): an anomalous
    # window that contains an integrase/transposase/recombinase/phage gene is the
    # IslandPath-DIMOB "compositional anomaly + mobility gene" rule. This fires far
    # more broadly than insertion-only corroboration.
    for dentry in diamond_idx_hits.values():
        desc = swissprot_data.get(dentry['sID'], {}).get('description', '')
        mob_cat = global_functions.mobility_evidence(desc)
        if mob_cat:
            qc = dentry['qcoords']
            mobility_loci.setdefault(dentry['qname'], []).append((qc[0], qc[-1]))
            # a mobility gene is a candidate-region feature (corroborates / seeds islands)
            region_features.append({'contig': dentry['qname'], 'start': qc[0], 'end': qc[-1],
                                    'etype': 'mobility', 'mobility': mob_cat,
                                    'donor_org': desc[:60]})
    # per-contig protein coverage, so a compositional anomaly with no protein hit
    # (a reference-bias / non-coding foreign region) is labelled 'unassigned'
    # rather than 'composition' -- the "no confident hit here is itself a signal"
    # case that the protein path is blind to.
    ctg_protein_ranges = {}
    for dentry in diamond_idx_hits.values():
        qc = dentry['qcoords']
        ctg_protein_ranges.setdefault(dentry['qname'], []).append((qc[0], qc[-1]))
    # First pass: per-contig window statistics; pool every window so the FDR is
    # controlled across the whole genome rather than per contig.
    per_contig = []      # (contig, reason, windows)
    pooled = []
    for ctg, seq in query_sequences.items():
        res = global_functions.composition_anomalies(
            seq, window=settings.window, step=settings.step,
            background=settings.background, local_span=settings.local_span,
            informative=settings.informative, score=settings.score)
        per_contig.append((ctg, res['reason'], res['windows']))
        pooled.extend(res['windows'])
    # Benjamini-Hochberg q-values + anomalous flag across the pooled windows.
    # N-rich (assembly-gap) windows carry a forced p=1.0 and are excluded from
    # the pool: they cannot be anomalous but would inflate the correction's n
    # on N-rich assemblies, making it needlessly conservative.
    testable_windows = [w for w in pooled if w.get('reason') != 'too_many_n']
    # --composition_zthreshold is a |z|: fdr_label_windows compares it with each
    # window's max |z| whichever --composition_score ranks the windows
    z_secondary = settings.zthreshold
    global_functions.fdr_label_windows(testable_windows, fdr=settings.fdr,
                                       z_secondary=z_secondary)
    for w in pooled:
        if w.get('reason') == 'too_many_n':
            w['q_value'] = ''
            w['anomalous'] = False
    n_anom = sum(1 for w in pooled if w['anomalous'])
    n_untestable = sum(1 for _, reason, _ in per_contig if reason != 'ok')
    with global_functions.atomic_write(path) as nf_comp:
        header = ['contig','start','end','gc','gc_z','tetra_dev','tetra_z','score',
                  'p_value','q_value','anomalous','overlaps_foreign_ins','overlaps_mobility','tier','reason']
        nf_comp.write('\t'.join(header)+'\n')
        for ctg, reason, windows in per_contig:
            if reason != 'ok':
                # contig too short / too few windows to estimate a background: flag
                # explicitly so the report does not read it as "clean".
                row = [ctg,'','','','','','','','','',False,False,False,'untestable',reason]
                nf_comp.write('\t'.join(map(str,row))+'\n')
                continue
            # merge once per contig, then bisect per window. These were
            # linear scans inside the window loop, and ctg_protein_ranges
            # holds one entry PER HIT -- so on a 5 Mb genome the coverage
            # test alone was thousands of windows x ~1e5 ranges.
            loci = global_functions.merge_intervals(foreign_loci.get(ctg, []))
            mob_loci = global_functions.merge_intervals(mobility_loci.get(ctg, []))
            protein_cov = global_functions.merge_intervals(ctg_protein_ranges.get(ctg, []))
            loci_ends = global_functions.interval_ends(loci)
            mob_ends = global_functions.interval_ends(mob_loci)
            cov_ends = global_functions.interval_ends(protein_cov)
            for w in windows:
                overlaps = global_functions.overlaps_any(loci, w['start'], w['end'], loci_ends)
                mob = global_functions.overlaps_any(mob_loci, w['start'], w['end'], mob_ends)
                if not w['anomalous']:
                    tier = 'background'
                elif overlaps or mob:
                    tier = 'strong'        # anomalous AND a foreign/mobility protein hit
                else:
                    tier = 'candidate'     # anomalous with no protein signal (possible non-coding/HGT island)
                row = [ctg, w['start'], w['end'], w['gc'], w['gc_z'], w['tetra_dev'],
                       w['tetra_z'], w['score'], round(w['p_value'],6), w['q_value'],
                       w['anomalous'], overlaps, mob, tier, reason]
                nf_comp.write('\t'.join(map(str,row))+'\n')
                # an anomalous window is a candidate-region feature (protein-independent);
                # tag it 'unassigned' when no protein hit covers it (reference-bias signal)
                if w['anomalous']:
                    covered = global_functions.overlaps_any(protein_cov, w['start'], w['end'], cov_ends)
                    region_features.append({'contig': ctg, 'start': w['start'], 'end': w['end'],
                                            'etype': 'composition' if covered else 'unassigned',
                                            'gc_z': w['gc_z'], 'tetra_z': w['tetra_z']})
    print(f'... done! Flagged {n_anom} anomalous window(s) at FDR<={settings.fdr}'
          f'{f"; {n_untestable} contig(s) untestable" if n_untestable else ""}'
          f' -> {output_basename}.composition.tsv')


def add_foreign_contig_features(region_features, outputs):
    """Whole-contig foreign detection: a contig whose confidently-assigned dominant
    family differs from the genome's dominant family is foreign relative to the rest
    of the assembly (a plasmid / prophage / contaminant assembled as its own contig
    has no intra-contig competitor and near-uniform composition, so nothing else
    flags it). Emit the whole contig as a foreign feature, scored by taxonomy."""
    genome_family_numBP = outputs.genome_family_numBP
    if not genome_family_numBP:
        return
    # the genome's family is the largest RESOLVED family: the unresolved
    # placeholder pools every cluster whose common taxon sits above family (a
    # UniRef50 run has many), so it can outweigh the host's family; taken as the
    # genome family it made every comparison below "not different" and switched
    # whole-contig detection off without a word
    resolved = {f: bp for f, bp in genome_family_numBP.items() if family_is_resolved(f)}
    if not resolved:
        return
    genome_family = max(resolved, key=lambda f: resolved[f])
    genome_lineage = outputs.genome_family_lineage.get(genome_family) or []
    for ctg, host in outputs.ctg_host_info.items():
        host_family = host.get('family')
        donor_lineage = host.get('lineage') or []
        if not families_differ(host_family, genome_family, donor_lineage, genome_lineage):
            continue
        # only trust a confident assignment (a nearest-relative guess is unreliable)
        if (host.get('confidence') or '').lower() == 'low':
            continue
        tax_dist = (global_functions.taxonomic_distance(genome_lineage, donor_lineage)
                    if genome_lineage and donor_lineage else None)
        start, end = outputs.ctg_extent.get(ctg, (1, host.get('numBP') or 1))
        region_features.append({'contig': ctg, 'start': start, 'end': end,
                                'etype': 'foreign_contig', 'tax_distance': tax_dist,
                                'donor_org': host_family, 'donor_family': host_family,
                                'host_family': genome_family})


def write_foreign_regions(path, output_basename, region_features, ctg_host_info, region_merge_gap):
    """Unified foreign-region caller: fuse every signal (insertions, organism-conflict
    subranges, compositional anomalies, mobility genes) into one ranked list of foreign
    regions, so foreign DNA that does not interrupt a single gene (intergenic inserts,
    multi-gene islands, prophage, contig-edge elements) is detected and scored too.
    Returns the summary rows for the run summary."""
    region_rows, summary_foreign_regions = call_foreign_regions(
        region_features, ctg_host_info, region_merge_gap=region_merge_gap)
    with global_functions.atomic_write(path) as nf_fr:
        nf_fr.write('\t'.join(FOREIGN_REGION_COLUMNS)+'\n')
        for row in region_rows:
            nf_fr.write('\t'.join(map(str,row))+'\n')
    print(f'Foreign-region caller: {len(region_rows)} region(s)'
          f' -> {output_basename}.foreign_regions.tsv')
    return summary_foreign_regions


def write_calls(path, ctgs_organisms_assignments_data, diamond_idx_hits):
    """INS/DEL calls; large identified insertions are reported separately in .ins.tsv."""
    with global_functions.atomic_write(path) as nf:
        # header
        header = ['contig','type','coord_system','start','end','length','within_protein']
        nf.write('\t'.join(map(str,header))+'\n')
        # write data
        for ctg,assignment_data in ctgs_organisms_assignments_data.items():
            rows = []
            # insertions are reported in query (contig) nucleotide coordinates (drift-free
            # content span, not the MSA-column frame)
            for call_type in ('INS_short','INS_large'):
                for call in assignment_data.get(call_type,[]):
                    feat = call['qcoords'][1]
                    start, end = feat['content_start'], feat['content_end']
                    within = diamond_idx_hits[call['called_within']]['sID']
                    rows.append((start, [ctg,call_type,'query',start,end,end-start+1,within]))
            # deletions are reported in reference (protein) amino-acid coordinates
            for call_type in ('DEL_short','DEL_large'):
                for call in assignment_data.get(call_type,[]):
                    feat = call['rcoords'][1]
                    start, end = feat['content_start'], feat['content_end']
                    within = diamond_idx_hits[call['called_within']]['sID']
                    rows.append((start, [ctg,call_type,'reference',start,end,end-start+1,within]))
            # sort by start coordinate and write
            for _,row in sorted(rows,key=lambda x: x[0]):
                nf.write('\t'.join(map(str,row))+'\n')


def _sha256_decompressed(path):
    import gzip
    import hashlib
    h = hashlib.sha256()
    try:
        with gzip.open(path, 'rb') as fo:
            for block in iter(lambda: fo.read(1 << 20), b''):
                h.update(block)
    except OSError:
        return None
    return h.hexdigest()


def alignment_provenance(diamond_file_path):
    """Ingest the alignment's provenance sidecar (written by `alienist align`) if it
    sits next to the alignment file, so the manifest reproduces the DIAMOND step.
    Returns (input_alignment, align_info, status, detail) and reports a stale,
    unreadable or absent sidecar."""
    align_info = None
    _sidecar_unreadable = None
    if diamond_file_path:
        _sidecar = os.path.splitext(diamond_file_path)[0] + '.align_info.json'
        for _cand in (diamond_file_path + '.align_info.json', _sidecar):
            if os.path.exists(_cand):
                try:
                    with open(_cand) as _fo:
                        align_info = json.load(_fo)
                    break
                except (OSError, ValueError) as _exc:
                    _sidecar_unreadable = f'{_cand}: {_exc}'
    input_alignment = provenance_module.file_provenance(diamond_file_path)
    # A sidecar that describes a DIFFERENT alignment (regenerated after it was
    # written, or hand-edited) would otherwise be recorded as this run's DIAMOND
    # provenance without comment. Compare and say so.
    if align_info is None and _sidecar_unreadable:
        _prov_status, _prov_detail = 'unreadable', _sidecar_unreadable
    else:
        _prov_status, _prov_detail = provenance_module.alignment_provenance_status(
            align_info, input_alignment)
        # a gzipped copy of the alignment the sidecar describes (aln.blast ->
        # aln.blast.gz, found through the extension fallback) differs only in its
        # compressed bytes; compare the content instead of calling it stale
        recorded_sha = ((align_info or {}).get('alignment_output') or {}).get('sha256')
        if (_prov_status == 'stale' and recorded_sha
                and global_functions.is_gzip_file(diamond_file_path)):
            if _sha256_decompressed(diamond_file_path) == recorded_sha:
                _prov_status, _prov_detail = 'matched', 'sha256 of the decompressed alignment equal'
    if _prov_status == 'stale':
        print(f'[WARNING] alignment provenance sidecar is stale: {_prov_detail}. '
              'The recorded DIAMOND command/version describe a different alignment file; '
              'run_info.json marks alignment_provenance_status="stale"', file=sys.stderr)
    elif _prov_status == 'unreadable':
        print(f'[WARNING] alignment provenance sidecar could not be read ({_prov_detail}); '
              'DIAMOND provenance is not recorded', file=sys.stderr)
    elif _prov_status == 'absent':
        print('[INFO] no alignment provenance sidecar (.align_info.json) next to the alignment; '
              'DIAMOND version/command are not recorded in run_info.json')
    return input_alignment, align_info, _prov_status, _prov_detail


def write_run_info(path, diamond_file_path, swissprot_db_file, fasta_query_file,
                   output_basename, execution_mode, parameters, counts, num_contigs,
                   summary_num_conflict_contigs, summary_foreign_regions):
    """The provenance manifest."""
    with global_functions.atomic_write(path) as nf:
        input_alignment, align_info, _prov_status, _prov_detail = alignment_provenance(diamond_file_path)
        run_info = {
            'tool': 'alienist parse',
            'alienist_version': ALIENIST_VERSION,
            'timestamp_utc': provenance_module.utc_timestamp(),
            'environment': provenance_module.environment(),
            'command': ['parse'] + sys.argv[1:],
            'input_alignment': input_alignment,
            'metadata_database': provenance_module.file_provenance(swissprot_db_file),
            'extra_metadata': [provenance_module.file_provenance(p)
                               for p in (parameters.get('extra_metadata') or [])],
            'query_fasta': provenance_module.file_provenance(fasta_query_file),
            'alignment_provenance': align_info,
            'alignment_provenance_status': _prov_status,
            'alignment_provenance_detail': _prov_detail,
            'output_basename': output_basename,
            'execution_mode': execution_mode,
            'parameters': parameters,
            # the exact scoring thresholds/weights that decided every call (defaults
            # overlaid by _calibration.json), so a call can be re-derived years later
            'stat_params': dict(global_functions.STAT_PARAMS),
            'counts': {
                'contigs': num_contigs,
                'short_insertions': counts.small_ins,
                'large_insertions': counts.large_ins,
                'large_insertions_identified': counts.large_ins_identified,
                'short_deletions': counts.small_dels,
                'large_deletions': counts.large_dels,
                'conflict_contigs': summary_num_conflict_contigs,
                'foreign_regions': len(summary_foreign_regions),
                'foreign_regions_called': sum(1 for r in summary_foreign_regions if r['call'] in ('high','medium')),
            },
        }
        json.dump(run_info, nf, indent=2)


def main(argv=None):
    argparser = build_parser()
    args = argparser.parse_args(argv)

    diamond_file_path = args.input
    swissprot_db_file = args.db
    output_basename = args.basename
    output_path = args.output
    do_not_split_id = args.do_not_split_id
    min_donor_ident = args.min_donor_identity if args.min_donor_identity is not None else args.expected_ident
    # the compositional anomaly scan runs by default (opt out with --no_composition_scan);
    # the old --composition_scan flag is accepted but redundant
    composition_scan = not args.no_composition_scan
    if args.composition_scan:
        # accepted for backward compatibility, but say so: silently ignoring a
        # flag a user deliberately passed is worse than a one-line notice
        print('NOTE: --composition_scan is deprecated and has no effect; the scan '
              'runs by default when --query is given (disable with --no_composition_scan)')
    composition = CompositionSettings(
        window=args.composition_window, step=args.composition_step,
        fdr=args.composition_fdr, zthreshold=args.composition_zthreshold,
        background=args.composition_background, local_span=args.composition_local_span,
        informative=args.composition_informative, score=args.composition_score)
    emit_foreign_regions = not args.no_foreign_regions

    def out(suffix):
        return os.path.join(output_path, output_basename + suffix)

    ### Validate the inputs, then load the optional taxonomy
    extra_metadata = list(args.extra_metadata or [])
    error = validate_inputs(swissprot_db_file, diamond_file_path, output_path, args.taxdump,
                            extra_metadata)
    if error:
        print(error)
        print('Terminating!')
        return 1
    remove_stale_outputs(out, writes={
        '.ins_regions.tsv': args.emit_ins_regions,
        '.composition.tsv': composition_scan and bool(args.query),
        '.foreign_regions.tsv': emit_foreign_regions,
        # classify's output describes the regions of the PREVIOUS parse
        '.region_taxonomy.tsv': False,
    })
    taxonomy_db = load_taxonomy(args.taxdump)

    ### Determine database format
    database_format = detect_metadata_format(swissprot_db_file, args.metadata_format)
    print(f'Using metadata format: {database_format}')

    ### Parse uniprot database
    print('Reading DIAMOND output (pass 1: collecting subject IDs)...',flush=True)
    try:
        swissprot_ids_to_import = collect_subject_ids(diamond_file_path, do_not_split_id)
    except DiamondFormatError as exc:
        print(f'ERROR: malformed DIAMOND alignment file {diamond_file_path}: {exc}')
        return 1
    print('Number of swissprot IDs to import determined at '+str(len(swissprot_ids_to_import)))
    if not swissprot_ids_to_import:
        print(f'WARNING: {diamond_file_path} contains no alignments; no organism can be assigned')

    try:
        swissprot_data = load_metadata(swissprot_db_file, database_format,
                                       swissprot_ids_to_import)
    except MetadataError as exc:
        print(f'ERROR: {exc}')
        print('Terminating!')
        return 1
    # further metadata files fill in only the IDs the main one lacks
    for extra_path in extra_metadata:
        still_wanted = swissprot_ids_to_import - set(swissprot_data)
        if not still_wanted:
            break
        extra_format = detect_metadata_format(extra_path, 'auto')
        try:
            extra = load_metadata(extra_path, extra_format, still_wanted)
        except MetadataError as exc:
            print(f'ERROR: extra metadata {extra_path}: {exc}')
            print('Terminating!')
            return 1
        print(f'Extra metadata {extra_path} ({extra_format}): {len(extra)} entr(y/ies) added')
        for sid, entry in extra.items():
            swissprot_data.setdefault(sid, entry)

    # Check that number of ids to import equals to the number returned (i.e. does the SQL query truncate on very long "swissprot_ids_to_import" lists?).
    # This is not fatal: alignment hits to IDs absent from the metadata are skipped during
    # parsing (counted as num_not_in_DB), which is expected with a metadata release that
    # differs slightly from the alignment database. A full mismatch usually means a header
    # split issue (try --do_not_split_id), so warn loudly but continue with what we have.
    if not len(swissprot_ids_to_import) == len(swissprot_data):
        n_missing = len(swissprot_ids_to_import) - len(swissprot_data)
        print(f'WARNING: {n_missing} of {len(swissprot_ids_to_import)} alignment subject ID(s) '
              f'were not found in the metadata (returned N={len(swissprot_data)}); those hits '
              f'will be skipped. If ALL are missing and your custom .faa headers contain "|" '
              f'signs, re-run with --do_not_split_id.')
        if len(swissprot_data) == 0:
            print('ERROR: no alignment subject IDs matched the metadata; nothing to analyse.')
            return 1

    ### Load query FASTA for GC content analysis (optional)
    try:
        query_sequences = load_query_sequences(args.query)
    except QueryFastaError as exc:
        print(f'ERROR: {exc}')
        return 1

    ### Parse DIAMOND output (second streaming pass over the file)
    try:
        diamond_idx_hits = parse_diamond_hits(diamond_file_path, swissprot_data,
                                              do_not_split_id=do_not_split_id)
    except DiamondFormatError as exc:
        print(f'ERROR: malformed DIAMOND alignment file {diamond_file_path}: {exc}')
        return 1

    mismatch = query_alignment_mismatch({e['qname'] for e in diamond_idx_hits.values()}, query_sequences)
    if mismatch:
        print(f'WARNING: {mismatch}')

    ### Derive the per-taxid and per-contig lookups
    indices = build_indices(diamond_idx_hits, swissprot_data)
    if indices.num_organism_taxid_collisions:
        print(f'WARNING: {indices.num_organism_taxid_collisions} organism name(s) map to more '
              'than one taxid in the metadata; the last-seen taxid is used for each name')

    ### Assign organisms per contig
    # One immutable bundle of the shared lookups, passed explicitly instead of
    # reaching for module globals: parse.main() is reentrant, and the worker
    # pool receives the context through its initializer.
    ctx = ParseContext(hits=diamond_idx_hits, identity_key=args.identity_key,
                       expected_ident=args.expected_ident, min_donor_ident=min_donor_ident,
                       lca_margin=args.lca_margin, taxids_sID_entry=indices.taxids_sID_entry,
                       taxids_numBP_tot=indices.taxids_numBP_tot,
                       taxid2organism=indices.taxid2organism, taxonomy_db=taxonomy_db)
    try:
        ctgs_organisms_assignments_data, execution_mode = assign_contigs(
            ctx, indices.ctg_diamond_idxs, args.threads)
    except WorkersInterrupted:
        return 130

    ### Scan the winners' alignments for insertions and deletions
    counts = detect_insertions_deletions(
        ctx, ctgs_organisms_assignments_data, swissprot_data, query_sequences,
        indices.ctg_coord_index, indices.ctg_coord_starts, indices.ctg_coord_max_end,
        args.min_ins_del_size)
    drop_gapped_sequences(diamond_idx_hits)
    print_identified_insertions(ctgs_organisms_assignments_data, counts)

    ### Write output (the output directory was created and validated up front)
    write_calls_overview(out('.calls_overview.tsv'), counts)
    if args.emit_ins_regions:
        write_ins_regions(out('.ins_regions.tsv'), ctgs_organisms_assignments_data)
    num_contigs = len(ctgs_organisms_assignments_data)

    ## Per-contig assignments, identified insertions and organism conflicts
    host_codon_ref = build_host_codon_reference(diamond_idx_hits, query_sequences)
    outputs = build_assignment_outputs(
        ctx, ctgs_organisms_assignments_data, indices.lineages_data, swissprot_data,
        query_sequences, host_codon_ref, args.foreign_rank_threshold)
    write_tsv(out('.query.tsv'), outputs.query_columns, outputs.query_rows)
    write_tsv(out('.ins.tsv'), outputs.ins_columns, outputs.ins_rows)
    write_tsv(out('.query_conflicts.tsv'), outputs.conflict_columns, outputs.conflict_rows)
    region_features = outputs.region_features

    ## Standalone compositional anomaly scan (independent of protein hits)
    if composition_scan:
        if not query_sequences:
            # the scan is on by default; only nag when the user explicitly asked for it
            if args.composition_scan:
                print('WARNING: --composition_scan requires --query FASTA; skipping composition scan')
        else:
            run_composition_scan(out('.composition.tsv'), output_basename, query_sequences,
                                 diamond_idx_hits, swissprot_data, outputs.summary_insertions,
                                 region_features, composition)

    ## Foreign regions: whole-contig features, then the unified caller
    add_foreign_contig_features(region_features, outputs)
    summary_foreign_regions = []
    if emit_foreign_regions:
        summary_foreign_regions = write_foreign_regions(
            out('.foreign_regions.tsv'), output_basename, region_features,
            outputs.ctg_host_info, args.region_merge_gap)

    write_calls(out('.calls.tsv'), ctgs_organisms_assignments_data, diamond_idx_hits)

    ## Write a human-readable run summary
    with global_functions.atomic_write(out('.summary.txt')) as nf:
        nf.write(render_run_summary(
            output_basename, num_contigs, outputs.summary_organism_numBP,
            outputs.summary_organism_contigs, outputs.summary_num_conflict_contigs,
            outputs.summary_assignment_confidence, outputs.summary_insertions,
            summary_foreign_regions, emit_foreign_regions=emit_foreign_regions))

    ## Write a provenance manifest
    parameters = {
        'metadata_format': database_format,
        'extra_metadata': extra_metadata,
        'identity_key': args.identity_key,
        'expected_ident': args.expected_ident,
        'min_donor_identity': min_donor_ident,
        'lca_margin': args.lca_margin,
        'min_ins_del_size': args.min_ins_del_size,
        'do_not_split_id': do_not_split_id,
        'threads': args.threads,
        'taxdump': args.taxdump,
        'foreign_rank_threshold': args.foreign_rank_threshold,
        'emit_foreign_regions': emit_foreign_regions,
        'region_merge_gap': args.region_merge_gap,
        'composition_scan': composition_scan,
        'composition_window': composition.window,
        'composition_step': composition.step,
        'composition_fdr': composition.fdr,
        'composition_zthreshold': composition.zthreshold,
        'composition_background': composition.background,
        'composition_local_span': composition.local_span,
        'composition_informative': composition.informative,
        'composition_score': composition.score,
        'emit_ins_regions': args.emit_ins_regions,
    }
    write_run_info(out('.run_info.json'), diamond_file_path, swissprot_db_file, args.query,
                   output_basename, execution_mode, parameters, counts, num_contigs,
                   outputs.summary_num_conflict_contigs, summary_foreign_regions)

    return 0


if __name__ == '__main__':
    sys.exit(main())
