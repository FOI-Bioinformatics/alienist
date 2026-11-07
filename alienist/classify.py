#!/usr/bin/env python3
"""Nucleotide taxonomic layer: name the foreign DNA the protein path cannot see.

Alienist's blastx layer is blind to insertions that are not a recognisable protein
(non-coding islands, IS elements, prophage). The composition scan FLAGS such regions
as anomalous but cannot say WHAT they are. This module classifies those regions of
interest (ROIs) with sourmash (k-mer MinHash) against a nucleotide reference database
and reports the best-matching organism per region -- the database-dependent identity
the protein path missed.

It runs only on ROIs, so the input is small (a handful of short sequences):
  - unidentified large insertions   (<basename>.ins_regions.tsv, from parse
    --emit_ins_regions)
  - anomalous composition windows    (<basename>.composition.tsv, anomalous == True)
Adjacent/overlapping ROIs are merged into larger spans (a 5 kb window is hash-poor;
merging raises k-mer support and classification confidence).

sourmash is an optional dependency: install with `pip install "alienist[classify]"`.
One or more reference databases are supplied with --sourmash_db; gather searches each
separately and the match with the largest fraction of the region is the best one. Each
database is first reduced to the genomes sharing a hash with any region; GTDB R226
representatives then took 2.7-9.3 min of CPU time and about 4 GB of memory on two genomes
(docs/usage.md). The output is <basename>.region_taxonomy.tsv. A region whose best match is a non-host taxon is flagged as a nucleotide-evidence foreign
call; a smaller non-host match below a host best match is reported but not scored.

Reference databases (k=31; download once, supply both for the best coverage -- genomic
islands are frequently prophage, so the viral DB matters as much as GTDB):
  - GTDB R226 (bacteria/archaea), scaled=1000, ~3.7 GB (reps) / ~21 GB (full):
    https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/gtdb-rs226/gtdb-reps-rs226-k31.dna.zip
  - NCBI viruses 2025.01 (phage/viral), scaled=50, ~1.4 GB:
    https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/ncbi-viruses-2025.01/ncbi-viruses-2025.01.dna.k=31.sig.zip
  Lineage CSVs (for sourmash tax) live alongside each. NOTE on --scaled: the query
  sketch scaled must be <= a database's scaled to keep its resolution, so pass
  --scaled 50 when including the viral DB (otherwise short prophage regions lose hashes).
"""

import argparse
import csv
import heapq
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

from alienist import cli_args
from alienist import global_functions
from alienist import regions as regions_module

log = logging.getLogger('alienist.classify')

software_description = 'Alienist classify: name flagged foreign regions with sourmash (nucleotide k-mer layer).'


# ---- ROI collection (pure) -------------------------------------------------

def read_ins_regions(path):
    """Parse's ROIs, tagged with their source for the merged region list."""
    return [(contig, start, end, 'ins')
            for contig, start, end in global_functions.read_ins_regions(path)]


def read_anomalous_windows(path):
    """Read anomalous windows from a .composition.tsv into [(contig, start, end, 'comp'), ...]."""
    out = []
    for r in global_functions.read_tsv(path):     # [] when the file is absent
        if str(r.get('anomalous', '')).strip() == 'True':
            try:
                out.append((r['contig'], int(r['start']), int(r['end']), 'comp'))
            except (KeyError, ValueError):
                continue
    return out


def merge_regions(regions, gap=0):
    """Merge overlapping/adjacent ROIs per contig. regions: (contig,start,end,source).
    Two regions merge when they overlap or sit within `gap` bp. Sources are unioned.
    Returns sorted [(contig, start, end, sources_csv), ...]."""
    by_contig = {}
    for contig, s, e, src in regions:
        by_contig.setdefault(contig, []).append((min(s, e), max(s, e), src))
    merged = []
    for contig in sorted(by_contig):
        spans = sorted(by_contig[contig])
        cur_s, cur_e, srcs = spans[0][0], spans[0][1], {spans[0][2]}
        for s, e, src in spans[1:]:
            if s <= cur_e + gap:
                cur_e = max(cur_e, e)
                srcs.add(src)
            else:
                merged.append((contig, cur_s, cur_e, ','.join(sorted(srcs))))
                cur_s, cur_e, srcs = s, e, {src}
        merged.append((contig, cur_s, cur_e, ','.join(sorted(srcs))))
    return merged


# ---- sourmash backend ------------------------------------------------------

def sourmash_available():
    return shutil.which('sourmash') is not None


_ANSI_ERASE = re.compile(r'\x1b\[[0-9;]*K')
_NO_QUERY_HASHES = 'no query hashes'
_UNREADABLE_DB_MARKERS = ('Invalid Zip archive', 'Error while reading signatures')


def _parse_matches(csv_path):
    """Matches from a sourmash gather/multigather CSV, in gather's order (largest
    remaining overlap first): [{name, f_match, bp, f_query}, ...]. `bp` is the overlap
    not already claimed by an earlier match; sourmash estimates it from the sketch, so
    it moves in steps of the database's scaled value. `f_query` is the same overlap as
    a fraction of the query's hashes at that scale."""
    with open(csv_path) as fo:
        rows = list(csv.DictReader(fo))
    matches = []
    for row in rows:
        # GTDB/viral signatures are named with the genome/lineage; fall back to the
        # source filename when a database ships unnamed signatures.
        name = row.get('name', '').strip()
        if not name:
            fn = row.get('filename', '').strip()
            name = os.path.splitext(os.path.basename(fn))[0] if fn else ''
        if not name:
            continue
        matches.append({'name': name, 'f_match': float(row.get('f_match', 0) or 0),
                        'bp': int(float(row.get('unique_intersect_bp', 0) or 0)),
                        'f_query': float(row.get('f_unique_to_query', 0) or 0)})
    return matches


def _stderr_tail(text, n=20):
    """Last n lines of a captured stderr, for error reporting."""
    # sourmash clears its progress line with an ANSI erase, also when not on a terminal
    return '\n'.join(_ANSI_ERASE.sub('', text or '').strip().splitlines()[-n:])


def _search_failure(command, returncode, stderr, ksize, scaled, db=None):
    """The error message for a failed sourmash search. A database that cannot be read
    is reported as that: sourmash raises a traceback for a truncated .zip, and the
    parameter hint would point away from the cause."""
    tail = _stderr_tail(stderr)
    if any(marker in stderr for marker in _UNREADABLE_DB_MARKERS):
        loading = re.findall(r"loading from '([^']+)'", stderr)
        which = f' {db or loading[-1]}' if db or loading else ''
        return (f'sourmash could not read the database{which} (exit {returncode}); the file '
                f'may be damaged or an incomplete download:\n{tail.splitlines()[-1]}')
    # the other common cause is a --ksize/--scaled mismatch against the database
    against = f' against {db}' if db else ''
    return (f'sourmash {command} failed{against} (exit {returncode}); check that --ksize '
            f'(here {ksize}) and --scaled (here {scaled}) are compatible with the '
            f'database(s):\n{tail}')


def _sig_md5_to_names(sig_path):
    """Map each signature's md5 -> the names carrying it, via `sourmash sig describe`.
    Regions of different sequence can sketch to the same hashes, and so the same md5
    (near-identical copies of a prophage or IS element differing only outside the
    sampled k-mers)."""
    r = subprocess.run(['sourmash', 'sig', 'describe', sig_path], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'sourmash sig describe failed (exit {r.returncode}):\n{_stderr_tail(r.stderr)}')
    out, name = {}, None
    for line in r.stdout.splitlines():
        line = line.strip()
        if line.startswith('signature:'):
            name = line.split(':', 1)[1].strip()
        elif line.startswith('md5:') and name is not None:
            out.setdefault(line.split(':', 1)[1].strip(), []).append(name)
            name = None
    return out


def _has_signatures(path):
    """Whether a zip saved by `sourmash prefetch` holds any signature. It is written
    even with no matches, and multigather refuses such a file."""
    try:
        with zipfile.ZipFile(path) as zf:
            return any(name.startswith('signatures/') for name in zf.namelist())
    except (OSError, zipfile.BadZipFile):
        return False


def _candidate_databases(sig, dbs, ksize, scaled, workdir):
    """For each database, the references sharing at least one hash with any region,
    saved as a small database of its own: [(db, path), ...]. Gather searches a whole database once per
    query, so with many regions most of the time goes on references that match none
    of them; this scans each database once.

    Each database is searched separately because prefetch reduces the query to the
    coarsest scaled among its databases, which would lose matches in a finer one.
    The candidate file keeps the database's name, since a signature without a name
    is reported by the name of the file holding it."""
    union = os.path.join(workdir, 'union.sig')
    r = subprocess.run(['sourmash', 'sig', 'merge', sig, '-k', str(ksize), '-o', union],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'sourmash sig merge failed (exit {r.returncode}):\n{_stderr_tail(r.stderr)}')
    candidates = []
    for i, db in enumerate(dbs):
        folder = os.path.join(workdir, f'candidates_{i}')
        os.makedirs(folder)
        stem = os.path.splitext(os.path.basename(db.rstrip(os.sep)))[0]
        out = os.path.join(folder, f'{stem}.zip')
        r = subprocess.run(['sourmash', 'prefetch', union, db, '--threshold-bp', '0',
                            '--save-matches', out], cwd=workdir, capture_output=True, text=True)
        # regions too short to hold a hash at this scale cannot match; multigather
        # accepts them, prefetch stops
        if r.returncode != 0 and _NO_QUERY_HASHES not in r.stderr:
            raise RuntimeError(_search_failure('prefetch', r.returncode, r.stderr, ksize, scaled, db))
        if r.returncode == 0 and _has_signatures(out):
            out = _without_oversized_viruses(out, ksize)
            if out:
                candidates.append((db, out))
    return candidates


def _without_oversized_viruses(path, ksize):
    """A candidate database without references named as viruses but too large to be a
    phage (MAX_VIRAL_GENOME_BP), or None if nothing remains. NCBI-viruses 2025.01 holds
    such entries: Salmonella phage S.Kent 1-2-1 sketches to about 3.2 Mb and matched 40
    of 40 random Salmonella LT2 windows, so it looks like a bacterial assembly. Removed
    before gather, so that it cannot claim hashes from a real phage."""
    with zipfile.ZipFile(path) as zf:
        if 'SOURMASH-MANIFEST.csv' not in zf.namelist():
            log.warning(f'{os.path.basename(path)} has no manifest; virus-named references '
                        'were not checked for size')
            return path
        lines = zf.read('SOURMASH-MANIFEST.csv').decode().splitlines()
    rows = list(csv.DictReader(line for line in lines if not line.startswith('#')))
    oversized = [r for r in rows if is_viral_name(r['name'])
                 and int(r['n_hashes']) * int(r['scaled']) > MAX_VIRAL_GENOME_BP]
    if not oversized:
        return path
    log.info(f'Ignoring {len(oversized)} virus-named reference(s) larger than '
             f'{MAX_VIRAL_GENOME_BP} bp: ' + '; '.join(sorted({r["name"] for r in oversized})))
    if len(oversized) == len(rows):
        return None
    folder, name = os.path.split(path)
    picklist = os.path.join(folder, 'oversized.csv')
    with open(picklist, 'w') as fo:
        fo.write('md5\n' + ''.join(f'{r["md5"]}\n' for r in oversized))
    os.makedirs(os.path.join(folder, 'kept'))
    kept = os.path.join(folder, 'kept', name)
    r = subprocess.run(['sourmash', 'sig', 'extract', path, '-k', str(ksize),
                        '--picklist', f'{picklist}:md5:md5:exclude', '-o', kept],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'sourmash sig extract failed (exit {r.returncode}):\n{_stderr_tail(r.stderr)}')
    return kept


def _gather_matches(sig, candidates, ksize, scaled):
    """Gather each region against each candidate database: md5 -> matches, largest
    fraction of the region first.

    Each database gets its own multigather. Given databases of different scaled values
    together, sourmash 4.9.4 stops with an AssertionError when a match in the coarser
    one raises the working scale, another reference still matches the rest of the
    query, and a finer database holds a match with no hash at that scale (seen with
    GTDB and NCBI-viruses). A query that avoids this still loses the finer database's
    resolution after the first coarse match. Separate searches keep it, but their
    matches can claim the same bases, so `bp` is only exclusive within a database
    (`db`). Matches are ranked by the fraction of the query's hashes, as gather does,
    not by bases: 5 kb holds about five hashes at scaled=1000, so a noisy estimate there
    lost to a finer database on bases alone. Ties go to the earlier database."""
    per_query = {}
    for i, (db, path) in enumerate(candidates):
        folder = os.path.join(os.path.dirname(path), 'gather')
        os.makedirs(folder)
        # per-query CSVs as <prefix>.<md5>.csv. Regions with the same sketch share an
        # md5 and so an output name; sourmash fails on the second unless overwriting is
        # allowed. Their searches are identical, so the overwrite loses nothing.
        r = subprocess.run(['sourmash', 'multigather', '--query', sig, '--db', path,
                            '--threshold-bp', '0', '-U', '--force-allow-overwrite-output'],
                           cwd=folder, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(_search_failure('multigather', r.returncode, r.stderr, ksize, scaled, db))
        for fn in os.listdir(folder):
            if fn.endswith('.csv'):
                matches = _parse_matches(os.path.join(folder, fn))
                for match in matches:
                    match['db'] = i
                per_query.setdefault(fn.split('.')[-2], []).append(matches)
    return {md5: list(heapq.merge(*lists, key=lambda m: -m['f_query'])) for md5, lists in per_query.items()}


# ---- orchestration ---------------------------------------------------------

def _regions_to_sketch(regions, query_index, min_len=0):
    """Split the merged ROIs into what gets sketched and what is reported untested.

    Returns (untested_results, entries, name_to_region, aliases): `entries` is one
    (name, sequence) per DISTINCT sequence, `aliases` maps a region whose sequence
    duplicates an earlier one to that first region's name. Two regions with the
    same sequence -- two copies of one IS element, both flagged, the common case
    for a mobile element -- sketch to the same md5, and `sourmash multigather -U`
    names its per-query outputs by md5: it detected the overwrite and failed the
    whole run. The duplicate is classified once and its result shared. Regions of
    different sequence can still share a sketch; _gather_matches and
    _sig_md5_to_names handle that."""
    untested = []
    entries = []
    name_to_region = {}
    aliases = {}
    seq_to_name = {}
    for contig, s, e, sources in regions:
        seq = query_index.get(contig)
        length = e - s + 1
        if seq is None or length < min_len:
            untested.append({'contig': contig, 'start': s, 'end': e, 'sources': sources,
                             'length': length, 'assigned_taxon': '', 'f_match': '',
                             'reason': 'too_short_or_missing'})
            continue
        name = f'{contig}:{s}-{e}'
        sub = seq[max(0, s - 1):e]
        if not sub:
            # an out-of-range region (stale ROI vs a different assembly)
            # would write a headerless-body FASTA record sourmash rejects
            untested.append({'contig': contig, 'start': s, 'end': e, 'sources': sources,
                             'length': length, 'assigned_taxon': '', 'f_match': '',
                             'reason': 'out_of_range'})
            continue
        name_to_region[name] = {'contig': contig, 'start': s, 'end': e,
                                'sources': sources, 'length': length}
        # orientation-independent: sourmash hashes canonical k-mers, so a copy
        # in the opposite orientation has the same md5 as the forward one
        key = min(sub.upper(), global_functions.revcomp(sub).upper())
        first = seq_to_name.get(key)
        if first is None:
            seq_to_name[key] = name
            entries.append((name, sub))
        else:
            aliases[name] = first
    return untested, entries, name_to_region, aliases


def classify_regions(regions, query_index, dbs, ksize=31, scaled=200, min_len=0):
    """Classify each merged ROI; return a list of result dicts. query_index maps
    contig -> sequence (str). `dbs` is one or more sourmash databases. Regions shorter
    than min_len are reported untested.

    All regions are sketched once. Each database is scanned once for the references
    sharing a hash with any region, and one `sourmash multigather` per database searches
    those: a flat .sig.zip (e.g. the 230k-sketch NCBI-viruses DB) is far too slow to
    scan per region."""
    dbs = [dbs] if isinstance(dbs, str) else list(dbs)
    results, entries, name_to_region, aliases = _regions_to_sketch(regions, query_index, min_len)
    workdir = tempfile.mkdtemp(prefix='alienist_classify_')
    try:
        # one FASTA of testable regions (header = contig:start-end), one record per
        # distinct sequence
        rfa = os.path.join(workdir, 'regions.fasta')
        with open(rfa, 'w') as fo:
            for name, sub in entries:
                fo.write(f'>{name}\n{sub}\n')

        if name_to_region:
            sig = os.path.join(workdir, 'regions.sig')
            r = subprocess.run(['sourmash', 'sketch', 'dna', '-p', f'k={ksize},scaled={scaled}',
                                rfa, '--singleton', '-o', sig], capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError(f'sourmash sketch failed (exit {r.returncode}):\n{_stderr_tail(r.stderr)}')
            md5_to_names = _sig_md5_to_names(sig)
            candidates = _candidate_databases(sig, dbs, ksize, scaled, workdir)
            matched = {}
            for md5, matches in _gather_matches(sig, candidates, ksize, scaled).items():
                if matches:
                    for name in md5_to_names.get(md5, ()):
                        matched[name] = matches
            for name, region in name_to_region.items():
                matches = matched.get(aliases.get(name, name))
                if matches:
                    region.update({'assigned_taxon': matches[0]['name'],
                                   'f_match': round(matches[0]['f_match'], 4),
                                   'match_bp': matches[0]['bp'], 'reason': 'ok',
                                   'matches': matches})
                else:
                    region.update({'assigned_taxon': '', 'f_match': '', 'reason': 'no_match'})
                results.append(region)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    return results


# Rank and qualifier words that appear in organism names but are not taxa. The
# host relation used to be "shares any token longer than three characters", with
# no such list, so 'subsp.' or 'strain' in the host name made Bacillus subtilis
# subsp. subtilis and Salmonella enterica strain LT2 "host" to a Francisella
# tularensis subsp. holarctica (strain LVS) genome.
_NAME_STOPWORDS = {
    'subsp', 'subspecies', 'strain', 'str', 'sp', 'spp', 'serovar', 'serotype', 'serogroup',
    'biovar', 'biotype', 'pathovar', 'pv', 'var', 'bv', 'cf', 'aff', 'isolate', 'clone',
    'candidatus', 'uncultured', 'unclassified', 'unidentified', 'bacterium', 'archaeon',
    'complete', 'genome', 'chromosome', 'plasmid', 'sequence', 'contig', 'scaffold',
    'draft', 'assembly', 'dna', 'whole', 'shotgun', 'partial', 'group', 'complex',
    'symbiont', 'endosymbiont', 'metagenome', 'environmental', 'sample',
}
# No phage above about 735 kb is known. Larger virus-named references are giant viruses
# of eukaryotes or, in NCBI-viruses, what look like bacterial assemblies.
MAX_VIRAL_GENOME_BP = 1_000_000
_VIRAL_WORDS = {'phage', 'virus', 'viruses', 'prophage', 'bacteriophage', 'virophage', 'viroid'}
# virus family, subfamily and order, and bacterial family endings: not genera
_HIGHER_RANK_SUFFIXES = ('viridae', 'virinae', 'virales', 'aceae')


def _name_tokens(name, keep_case=False):
    """Word tokens of an organism/signature name, lower-cased unless keep_case, with
    punctuation and bracketed qualifiers stripped and accession-like tokens
    (GCF_000006945.2, NC_001416.1, ASM694v2, LT2) dropped."""
    text = str(name or '')
    for ch in '()[]{},;:=/|"\'':
        text = text.replace(ch, ' ')
    out = []
    for tok in text.split():
        tok = tok.strip('.')
        if not keep_case:
            tok = tok.lower()
        if not tok or any(c.isdigit() for c in tok) or '_' in tok:
            continue
        out.append(tok)
    return out


def taxon_genus(name):
    """The genus a sourmash signature / organism name refers to, or None.

    The first capitalised token that is neither an accession, a rank or qualifier
    word (_NAME_STOPWORDS), a viral word nor a family or order name (_HIGHER_RANK_
    SUFFIXES), lower-cased. 'GCF_000006945.2 Salmonella enterica subsp. enterica
    serovar Typhimurium str. LT2' -> 'salmonella'; 'Francisella tularensis subsp.
    holarctica (strain LVS)' -> 'francisella'; 'uncultured bacterium' -> None.
    A genus name is capitalised: without that test 'uncultured human fecal virus'
    read as genus 'human', and 'Myoviridae environmental samples' as 'myoviridae'."""
    for tok in _name_tokens(name, keep_case=True):
        low = tok.lower()
        if (low in _NAME_STOPWORDS or low in _VIRAL_WORDS or len(tok) < 3
                or not tok[0].isupper() or low.endswith(_HIGHER_RANK_SUFFIXES)):
            continue
        return low
    return None


def is_viral_name(name):
    """Whether a signature name is a virus/phage (NCBI-viruses database entries
    such as 'NC_001416.1 Escherichia phage Lambda, complete genome')."""
    return any(tok in _VIRAL_WORDS for tok in _name_tokens(name))


def _host_tokens(query_tsv):
    """The host genus (as a one-element set, the shape the relation test takes)
    of the dominant organism in .query.tsv, counting only each contig's first
    assignment: only that one has to reach --expected_ident, so with a low
    --min_donor_identity later assignments can outweigh the host and every host
    match would read as foreign. Empty when the file is absent or the name carries
    no genus."""
    bp_by_name = {}
    for r in global_functions.read_tsv(query_tsv):    # [] when the file is absent
        if str(r.get('assignment_iteration', '0')) != '0':
            continue
        try:
            bp_by_name[r.get('name', '')] = bp_by_name.get(r.get('name', ''), 0) + int(r.get('numBP_uniq', 0) or 0)
        except ValueError:
            continue
    if not bp_by_name:
        return set()
    host = max(bp_by_name, key=bp_by_name.get)
    genus = taxon_genus(host)
    return {genus} if genus else set()


# Below this much shared sequence a foreign best match counts as weak: it is reported
# but gives no score bonus. Measured with the host genus removed from GTDB R226
# representatives (docs/usage.md); at that database's scaled=1000 it is three hashes.
DEFAULT_MIN_FOREIGN_BP = 3000


def is_foreign_to_host(taxon, host_tokens):
    """Relation of a classified region's taxon to the host: 'foreign', 'host' or
    '' (undetermined).

    A viral / phage match is foreign whatever genus its name carries: phage are
    named after their host ('Escherichia phage Lambda'), so a token rule could
    never call the prophage -- the case the viral database exists for -- foreign
    to an Escherichia host (region_relation asks such a match to cover part of
    the reference before it counts). Otherwise the taxon's genus is compared with the
    host's: a different genus is foreign, the same genus is host (k-mer matches
    between species of one genus are too common to call foreign). A name with no
    recognisable genus is undetermined."""
    if not taxon:
        return ''
    # checked before the host is needed: phage are foreign to any host, and an
    # unreadable host name used to leave a phage match blank
    if is_viral_name(taxon):
        return 'foreign'
    if not host_tokens:
        return ''
    genus = taxon_genus(taxon)
    if genus is None:
        return ''
    return 'host' if genus in host_tokens else 'foreign'


# A viral best match whose name gives no genus other than the host's is foreign only
# because of its viral word. Such a match also has to cover this fraction of the
# reference (f_match). NCBI-viruses 2025.01 holds bacterial-looking assemblies named
# as phage of the host genus that the 1 Mb limit misses (Escherichia phage ECO111 5-P,
# 612 kb, shared 3.5-4.6 kb with Salmonella regions, f_match below 0.01); at 0.1 such
# an entry needs about 60 kb shared, a 48 kb phage about 5 kb. A judgement, not a
# calibration: no prophage benchmark was available.
MIN_VIRAL_NAME_F_MATCH = 0.1


def _foreign_by_viral_name_alone(taxon, host_tokens):
    """Whether is_foreign_to_host calls `taxon` foreign only because its name is
    viral: the name carries the host genus, no readable genus, or the host is unknown."""
    if not is_viral_name(taxon):
        return False
    genus = taxon_genus(taxon)
    return not host_tokens or genus is None or genus in host_tokens


def region_relation(region, host_tokens, min_foreign_bp=DEFAULT_MIN_FOREIGN_BP):
    """host_relation of a classified region: is_foreign_to_host, except that a foreign
    best match is 'weak' when it shares less than min_foreign_bp with the region, or
    when it is foreign by its viral name alone and covers less than
    MIN_VIRAL_NAME_F_MATCH of the reference. When the host genus is absent from the
    database, a native region's best match can be whatever shares a few k-mers with
    it, so such a match says little; and a large virus-named reference sharing a few
    kb may be a mislabelled bacterial assembly."""
    taxon = region.get('assigned_taxon', '')
    relation = is_foreign_to_host(taxon, host_tokens)
    if relation != 'foreign':
        return relation
    bp = region.get('match_bp')
    if isinstance(bp, int) and bp < min_foreign_bp:
        return 'weak'
    if _foreign_by_viral_name_alone(taxon, host_tokens):
        try:
            f_match = float(region.get('f_match') or 0)
        except (TypeError, ValueError):
            f_match = 0.0
        if f_match < MIN_VIRAL_NAME_F_MATCH:
            return 'weak'
    return relation


def nonhost_match(matches, host_tokens):
    """The non-host signal below a region's top match: (taxon, bp), or ('', '').

    The top match sets assigned_taxon and host_relation, and in a region that is
    mostly host DNA it is the host, however foreign the insert it contains. `taxon`
    is the largest later match that is foreign to the host; `bp` sums all such
    matches from one database, the database with the largest sum, because matches
    from different databases can claim the same bases. Empty when the top match is itself foreign, because the relation then
    already says so. This is reported only and does not affect the score: such a
    match can rest on very few k-mers, and DNA shared between related genera can
    produce one."""
    if not matches or is_foreign_to_host(matches[0]['name'], host_tokens) == 'foreign':
        return '', ''
    foreign = [m for m in matches[1:] if is_foreign_to_host(m['name'], host_tokens) == 'foreign']
    if not foreign:
        return '', ''
    by_db = {}
    for m in foreign:
        by_db[m.get('db', 0)] = by_db.get(m.get('db', 0), 0) + m.get('bp', 0)
    return foreign[0]['name'], max(by_db.values())


def write_results(results, host_tokens, out_path, min_foreign_bp=DEFAULT_MIN_FOREIGN_BP):
    cols = ['contig', 'start', 'end', 'length', 'sources', 'assigned_taxon', 'f_match', 'match_bp',
            'host_relation', 'nonhost_taxon', 'nonhost_bp', 'reason']
    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, 'w') as fo:
        fo.write('\t'.join(cols) + '\n')
        for r in results:
            nonhost_taxon, nonhost_bp = nonhost_match(r.get('matches'), host_tokens)
            row = dict(r, host_relation=region_relation(r, host_tokens, min_foreign_bp),
                       nonhost_taxon=nonhost_taxon, nonhost_bp=nonhost_bp)
            fo.write('\t'.join(str(row.get(c, '')) for c in cols) + '\n')


def backfill_foreign_regions(fr_path, results, host_tokens, min_foreign_bp=DEFAULT_MIN_FOREIGN_BP):
    """Back-populate nucleotide_taxon/nucleotide_relation in .foreign_regions.tsv
    from the region-taxonomy results and re-score the affected rows, so the
    nucleotide bonus documented in regions.score_region actually takes effect
    (parse writes both columns empty; without this step the bonus could never
    fire). Rows are matched to classified regions by coordinate overlap; the file
    is rewritten atomically, re-ranked by the updated confidence. Returns the
    number of rows updated."""
    if not os.path.exists(fr_path):
        return 0
    with open(fr_path) as fo:
        # restkey/restval: a stray tab in a free-text column (donor_org carries a
        # raw UniProt description) would otherwise put a None key in the row, and
        # DictWriter's default extrasaction='raise' turns that into a ValueError
        # AFTER sourmash has already run
        reader = csv.DictReader(fo, delimiter='\t', restkey='_overflow', restval='')
        header = reader.fieldnames
        rows = list(reader)
    if not rows or not header:
        return 0
    if 'nucleotide_relation' not in header:
        log.warning(f'{os.path.basename(fr_path)} has no nucleotide_relation column '
                    '(written by an older version); skipping back-population')
        return 0
    n_overflow = sum(1 for r in rows if r.pop('_overflow', None))
    if n_overflow:
        log.warning(f'{n_overflow} row(s) in {os.path.basename(fr_path)} had more fields '
                    'than the header (a tab inside a text column); extra fields ignored')
    classified = [r for r in results if r.get('assigned_taxon')]
    updated = 0
    for row in rows:
        try:
            row_start, row_end = int(row['start']), int(row['end'])
        except (KeyError, ValueError):
            continue
        best = None
        for res in classified:
            if res.get('contig') != row.get('contig'):
                continue
            ovlp = min(row_end, int(res['end'])) - max(row_start, int(res['start'])) + 1
            if ovlp > 0 and (best is None
                             or float(res.get('f_match') or 0) > float(best.get('f_match') or 0)):
                best = res
        if best is None:
            continue
        row['nucleotide_taxon'] = best['assigned_taxon']
        row['nucleotide_relation'] = region_relation(best, host_tokens, min_foreign_bp)
        row['nucleotide_nonhost_taxon'], row['nucleotide_nonhost_bp'] = nonhost_match(
            best.get('matches'), host_tokens)
        sig = regions_module.signals_from_row(row)
        score, call, n_ev_count, _ev = regions_module.score_region(
            sig['tax_distance'], sig['host_confidence'], sig['gc_z'], sig['tetra_z'],
            sig['mobility'], sig['nucleotide_relation'], tsd=sig['tsd'])
        row['confidence'] = score
        row['call'] = call
        # n_evidence must move with the score: score_region counts 'nucleotide' as a
        # contributing signal once the relation is set, so leaving the old count
        # makes the two columns disagree within the same row
        if 'n_evidence' in header:
            row['n_evidence'] = n_ev_count
        updated += 1
    if updated:
        rows.sort(key=lambda r: float(r.get('confidence') or 0), reverse=True)
        tmp_path = fr_path + '.tmp'
        with open(tmp_path, 'w', newline='') as fo:
            # lineterminator: csv defaults to CRLF, but parse writes LF, so without
            # this classify silently changes the file's line endings
            writer = csv.DictWriter(fo, fieldnames=header, delimiter='\t',
                                    extrasaction='ignore', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp_path, fr_path)
    return updated


def refresh_run_summary(base, databases, n_backfilled):
    """Bring parse's .summary.txt and .run_info.json in line with the re-scored
    .foreign_regions.tsv. Re-scoring can lift a region to medium or high; left
    alone, the summary still said "0 of N" and run_info counted 0 called regions
    while the report, which reads the TSV, showed the new call."""
    import json
    from alienist import parse as parse_module
    rows = global_functions.read_tsv(base + '.foreign_regions.tsv')
    summary_rows = []
    for r in rows:
        summary_rows.append({
            'contig': r.get('contig', ''), 'start': r.get('start', ''), 'end': r.get('end', ''),
            'call': r.get('call', ''), 'confidence': r.get('confidence') or 0,
            'etypes': [e for e in (r.get('evidence_types') or '').split(',') if e],
            'donor': r.get('top_donor_family', '')})
    summary_path = base + '.summary.txt'
    if os.path.exists(summary_path):
        text = open(summary_path).read()
        cut = text.find(parse_module.FOREIGN_REGIONS_SECTION_MARKER)
        if cut >= 0:
            with global_functions.atomic_write(summary_path) as fo:
                fo.write(text[:cut] + parse_module.render_foreign_regions_section(summary_rows))
    info_path = base + '.run_info.json'
    if os.path.exists(info_path):
        try:
            with open(info_path) as fo:
                info = json.load(fo)
        except (OSError, ValueError):
            return
        counts = info.setdefault('counts', {})
        counts['foreign_regions'] = len(rows)
        counts['foreign_regions_called'] = sum(1 for r in rows if r.get('call') in ('high', 'medium'))
        info['nucleotide_layer'] = {'tool': 'alienist classify',
                                    'databases': [os.path.basename(d) for d in databases],
                                    'regions_rescored': n_backfilled}
        with global_functions.atomic_write(info_path) as fo:
            json.dump(info, fo, indent=2)


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')
    ap = argparse.ArgumentParser(description=software_description)
    ap.add_argument('-i', '--input', required=True, help='Parse output directory')
    ap.add_argument('-b', '--basename', default='out', help='Basename of the parse outputs (default: out)')
    ap.add_argument('-q', '--query', required=True, help='Query FASTA (the assembly)')
    ap.add_argument('--sourmash_db', required=True, nargs='+', action='extend', help='One or more sourmash reference databases (.zip/.sbt.zip/.lca.json). Search several at once, e.g. GTDB R226 (bacteria/archaea, k=31 scaled=1000) AND NCBI-viruses 2025.01 (phage, k=31 scaled=50) -- prophage islands are the common blind spot. See the module docstring for download URLs')
    ap.add_argument('-o', '--output', default=None, help='Output TSV (default: <input>/<basename>.region_taxonomy.tsv)')
    ap.add_argument('--ksize', default=31, type=cli_args.positive_int, help='sourmash k-mer size; must match the database (GTDB/NCBI-viruses offer k=21/31/51) (default: 31)')
    ap.add_argument('--scaled', default=200, type=cli_args.positive_int, help='Query sketch scaled factor. Keep it <= the smallest database scaled to preserve that DB\'s resolution: use 1000 for GTDB-only, but 50 when searching the NCBI-viruses DB so short prophage regions keep enough hashes (default: 200)')
    ap.add_argument('--merge_gap', default=5000, type=cli_args.non_negative_int, help='Merge ROIs within this many bp (default: 5000)')
    ap.add_argument('--min_region_len', default=2000, type=cli_args.non_negative_int, help='Skip merged regions shorter than this (too hash-poor to classify) (default: 2000)')
    ap.add_argument('--min_foreign_bp', default=DEFAULT_MIN_FOREIGN_BP, type=cli_args.non_negative_int, help='A foreign best match sharing less than this many bp with the region gets host_relation "weak" and no score bonus (default: %(default)s)')
    args = ap.parse_args(argv)

    if not sourmash_available():
        log.error('sourmash not found on PATH. Install with: pip install "alienist[classify]"')
        return 1
    missing = [d for d in args.sourmash_db if not os.path.exists(d)]
    if missing:
        log.error(f'sourmash database(s) not found: {missing}')
        return 1
    # sourmash runs in a temporary working directory, so a relative database
    # path that passed the check above would not be found from there
    args.sourmash_db = [os.path.abspath(d) for d in args.sourmash_db]

    base = os.path.join(args.input, args.basename)
    # a mistyped --input or --basename finds no file at all, which is different from
    # a run that flagged nothing, and used to exit 0 as if it were
    if not any(os.path.exists(base + suffix) for suffix in
               ('.query.tsv', '.ins_regions.tsv', '.composition.tsv')):
        log.error(f'no parse outputs found for {base}.*; check --input and --basename')
        return 1
    regions = read_ins_regions(base + '.ins_regions.tsv') + read_anomalous_windows(base + '.composition.tsv')
    if not regions:
        log.warning('No regions of interest found (.ins_regions.tsv / anomalous .composition.tsv). '
                    'They need parse with --emit_ins_regions, or with --query for the composition scan.')
        return 0
    merged = merge_regions(regions, gap=args.merge_gap)
    log.info(f'{len(regions)} ROI(s) -> {len(merged)} merged region(s) to classify')

    # gzip-aware like align, parse and screen (screen forwards its --query here)
    query_index = {rec.id: str(rec.seq) for rec in global_functions.iter_fasta_records(args.query)}

    try:
        results = classify_regions(merged, query_index, args.sourmash_db,
                                   ksize=args.ksize, scaled=args.scaled, min_len=args.min_region_len)
    except RuntimeError as exc:
        log.error(str(exc))
        return 1
    host_tokens = _host_tokens(base + '.query.tsv')
    out_path = args.output or (base + '.region_taxonomy.tsv')
    write_results(results, host_tokens, out_path, args.min_foreign_bp)
    n_class = sum(1 for r in results if r.get('reason') == 'ok')
    n_tested = sum(1 for r in results if r.get('reason') in ('ok', 'no_match'))
    relations = [region_relation(r, host_tokens, args.min_foreign_bp) for r in results]
    n_foreign, n_weak, n_host = (relations.count(rel) for rel in ('foreign', 'weak', 'host'))
    n_nonhost = sum(1 for r in results if nonhost_match(r.get('matches'), host_tokens)[0])
    log.info(f'Classified {n_class}/{len(results)} region(s); {n_foreign} foreign to host, '
             f'{n_weak} with a weak foreign match, {n_nonhost} with a smaller non-host match -> {out_path}')
    if host_tokens and n_class and not n_host:
        log.warning(f'No region matched the host genus ({", ".join(sorted(host_tokens))}). If the '
                    'database does not contain it, native regions read as foreign, also above '
                    '--min_foreign_bp when a related genus is present; see docs/usage.md')
    n_backfilled = backfill_foreign_regions(base + '.foreign_regions.tsv', results, host_tokens,
                                            args.min_foreign_bp)
    if n_backfilled:
        refresh_run_summary(base, args.sourmash_db, n_backfilled)
    if n_backfilled:
        log.info(f'Back-populated the nucleotide taxon/relation into {n_backfilled} '
                 f'foreign region(s) and re-scored them')
    if n_tested and n_class == 0:
        log.warning('No region matched any database; if this is unexpected, check that '
                    f'--ksize {args.ksize} and --scaled {args.scaled} match the database sketch parameters')
    return 0


if __name__ == '__main__':
    sys.exit(main())
