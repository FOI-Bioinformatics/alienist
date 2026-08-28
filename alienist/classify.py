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
One or more reference databases are supplied with --sourmash_db; gather searches them
together and picks the best match. The output is <basename>.region_taxonomy.tsv. A
region matched to a non-host taxon is flagged as a nucleotide-evidence foreign call.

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
import logging
import os
import shutil
import subprocess
import sys
import tempfile

log = logging.getLogger('alienist.classify')

software_description = 'Alienist classify: name flagged foreign regions with sourmash (nucleotide k-mer layer).'


# ---- ROI collection (pure) -------------------------------------------------

def read_ins_regions(path):
    """Read a parse .ins_regions.tsv into [(contig, start, end, 'ins'), ...]."""
    out = []
    if not os.path.exists(path):
        return out
    with open(path) as fo:
        fo.readline()   # header
        for line in fo:
            f = line.rstrip('\n').split('\t')
            if len(f) >= 3:
                out.append((f[0], int(f[1]), int(f[2]), 'ins'))
    return out


def read_anomalous_windows(path):
    """Read anomalous windows from a .composition.tsv into [(contig, start, end, 'comp'), ...]."""
    out = []
    if not os.path.exists(path):
        return out
    with open(path) as fo:
        rows = list(csv.DictReader(fo, delimiter='\t'))
    for r in rows:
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


def _parse_best_match(csv_path):
    """Best (top) match from a sourmash gather/multigather CSV: {name, f_match}."""
    with open(csv_path) as fo:
        rows = list(csv.DictReader(fo))
    if not rows:
        return None
    best = rows[0]
    # GTDB/viral signatures are named with the genome/lineage; fall back to the source
    # filename when a database ships unnamed signatures.
    name = best.get('name', '').strip()
    if not name:
        fn = best.get('filename', '').strip()
        name = os.path.splitext(os.path.basename(fn))[0] if fn else ''
    return {'name': name, 'f_match': float(best.get('f_match', 0) or 0)}


def _stderr_tail(text, n=20):
    """Last n lines of a captured stderr, for error reporting."""
    return '\n'.join((text or '').strip().splitlines()[-n:])


def _sig_md5_to_name(sig_path):
    """Map each signature's md5 -> its name, via `sourmash sig describe`."""
    r = subprocess.run(['sourmash', 'sig', 'describe', sig_path], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f'sourmash sig describe failed (exit {r.returncode}):\n{_stderr_tail(r.stderr)}')
    out, name = {}, None
    for line in r.stdout.splitlines():
        line = line.strip()
        if line.startswith('signature:'):
            name = line.split(':', 1)[1].strip()
        elif line.startswith('md5:') and name is not None:
            out[line.split(':', 1)[1].strip()] = name
            name = None
    return out


# ---- orchestration ---------------------------------------------------------

def classify_regions(regions, query_index, dbs, ksize=31, scaled=200, min_len=0):
    """Classify each merged ROI; return a list of result dicts. query_index maps
    contig -> sequence (str). `dbs` is one or more sourmash databases. Regions shorter
    than min_len are reported untested.

    All regions are sketched once and run through a SINGLE `sourmash multigather` call
    so each (large) database is loaded only once -- a flat .sig.zip (e.g. the 230k-sketch
    NCBI-viruses DB) is far too slow to reload per region."""
    dbs = [dbs] if isinstance(dbs, str) else list(dbs)
    results = []
    workdir = tempfile.mkdtemp(prefix='alienist_classify_')
    try:
        # build one FASTA of testable regions (header = contig:start-end)
        rfa = os.path.join(workdir, 'regions.fasta')
        name_to_region = {}
        with open(rfa, 'w') as fo:
            for contig, s, e, sources in regions:
                seq = query_index.get(contig)
                length = e - s + 1
                if seq is None or length < min_len:
                    results.append({'contig': contig, 'start': s, 'end': e, 'sources': sources,
                                    'length': length, 'assigned_taxon': '', 'f_match': '',
                                    'reason': 'too_short_or_missing'})
                    continue
                name = f'{contig}:{s}-{e}'
                sub = seq[max(0, s - 1):e]
                if not sub:
                    # an out-of-range region (stale ROI vs a different assembly)
                    # would write a headerless-body FASTA record sourmash rejects
                    results.append({'contig': contig, 'start': s, 'end': e, 'sources': sources,
                                    'length': length, 'assigned_taxon': '', 'f_match': '',
                                    'reason': 'out_of_range'})
                    continue
                name_to_region[name] = {'contig': contig, 'start': s, 'end': e,
                                        'sources': sources, 'length': length}
                fo.write(f'>{name}\n{sub}\n')

        if name_to_region:
            sig = os.path.join(workdir, 'regions.sig')
            r = subprocess.run(['sourmash', 'sketch', 'dna', '-p', f'k={ksize},scaled={scaled}',
                                rfa, '--singleton', '-o', sig], capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError(f'sourmash sketch failed (exit {r.returncode}):\n{_stderr_tail(r.stderr)}')
            md5_to_name = _sig_md5_to_name(sig)
            # one multigather: each DB loaded once; per-query CSVs as <prefix>.<md5>.csv
            r = subprocess.run(['sourmash', 'multigather', '--query', sig, '--db'] + dbs +
                               ['--threshold-bp', '0', '-U'], cwd=workdir, capture_output=True, text=True)
            if r.returncode != 0:
                # the common cause is a --ksize/--scaled mismatch against the database
                raise RuntimeError(
                    f'sourmash multigather failed (exit {r.returncode}); check that --ksize '
                    f'(here {ksize}) and --scaled (here {scaled}) are compatible with the '
                    f'database(s):\n{_stderr_tail(r.stderr)}')
            matched = {}
            for fn in os.listdir(workdir):
                if not fn.endswith('.csv'):
                    continue
                md5 = fn.split('.')[-2]
                name = md5_to_name.get(md5)
                if name is None:
                    continue
                best = _parse_best_match(os.path.join(workdir, fn))
                if best and best['name']:
                    matched[name] = best
            for name, region in name_to_region.items():
                best = matched.get(name)
                if best:
                    region.update({'assigned_taxon': best['name'],
                                   'f_match': round(best['f_match'], 4), 'reason': 'ok'})
                else:
                    region.update({'assigned_taxon': '', 'f_match': '', 'reason': 'no_match'})
                results.append(region)
    finally:
        shutil.rmtree(workdir, ignore_errors=True)
    return results


def _host_tokens(query_tsv):
    """Lower-case name tokens of the dominant host organism (from .query.tsv), for the
    foreign cross-reference. Empty when the file is absent."""
    if not os.path.exists(query_tsv):
        return set()
    bp_by_name = {}
    with open(query_tsv) as fo:
        for r in csv.DictReader(fo, delimiter='\t'):
            try:
                bp_by_name[r.get('name', '')] = bp_by_name.get(r.get('name', ''), 0) + int(r.get('numBP_uniq', 0) or 0)
            except ValueError:
                continue
    if not bp_by_name:
        return set()
    host = max(bp_by_name, key=bp_by_name.get)
    return {t for t in host.lower().replace('(', ' ').replace(')', ' ').split() if len(t) > 3}


def is_foreign_to_host(taxon, host_tokens):
    """A region taxon is foreign when its name shares no genus/species token with the host."""
    if not taxon or not host_tokens:
        return ''
    toks = {t for t in taxon.lower().replace('(', ' ').replace(')', ' ').split() if len(t) > 3}
    return 'foreign' if toks.isdisjoint(host_tokens) else 'host'


def write_results(results, host_tokens, out_path):
    cols = ['contig', 'start', 'end', 'length', 'sources', 'assigned_taxon', 'f_match',
            'host_relation', 'reason']
    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, 'w') as fo:
        fo.write('\t'.join(cols) + '\n')
        for r in results:
            rel = is_foreign_to_host(r.get('assigned_taxon', ''), host_tokens)
            fo.write('\t'.join(str(r.get(c, '')) if c != 'host_relation' else rel for c in cols) + '\n')


def backfill_foreign_regions(fr_path, results, host_tokens):
    """Back-populate nucleotide_taxon/nucleotide_relation in .foreign_regions.tsv
    from the region-taxonomy results and re-score the affected rows, so the
    nucleotide bonus documented in regions.score_region actually takes effect
    (parse writes both columns empty; without this step the bonus could never
    fire). Rows are matched to classified regions by coordinate overlap; the file
    is rewritten atomically, re-ranked by the updated confidence. Returns the
    number of rows updated."""
    if not os.path.exists(fr_path):
        return 0
    try:
        from alienist import regions as regions_module
    except ImportError:
        import regions as regions_module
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
        row['nucleotide_relation'] = is_foreign_to_host(best['assigned_taxon'], host_tokens)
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


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')
    ap = argparse.ArgumentParser(description=software_description)
    ap.add_argument('-i', '--input', required=True, help='Parse output directory')
    ap.add_argument('-b', '--basename', default='out', help='Basename of the parse outputs (default: out)')
    ap.add_argument('-q', '--query', required=True, help='Query FASTA (the assembly)')
    ap.add_argument('--sourmash_db', required=True, nargs='+', help='One or more sourmash reference databases (.zip/.sbt.zip/.lca.json). Search several at once, e.g. GTDB R226 (bacteria/archaea, k=31 scaled=1000) AND NCBI-viruses 2025.01 (phage, k=31 scaled=50) -- prophage islands are the common blind spot. See the module docstring for download URLs')
    ap.add_argument('-o', '--output', default=None, help='Output TSV (default: <input>/<basename>.region_taxonomy.tsv)')
    ap.add_argument('--ksize', default=31, type=int, help='sourmash k-mer size; must match the database (GTDB/NCBI-viruses offer k=21/31/51) (default: 31)')
    ap.add_argument('--scaled', default=200, type=int, help='Query sketch scaled factor. Keep it <= the smallest database scaled to preserve that DB\'s resolution: use 1000 for GTDB-only, but 50 when searching the NCBI-viruses DB so short prophage regions keep enough hashes (default: 200)')
    ap.add_argument('--merge_gap', default=5000, type=int, help='Merge ROIs within this many bp (default: 5000)')
    ap.add_argument('--min_region_len', default=2000, type=int, help='Skip merged regions shorter than this (too hash-poor to classify) (default: 2000)')
    args = ap.parse_args(argv)

    if not sourmash_available():
        log.error('sourmash not found on PATH. Install with: pip install "alienist[classify]"')
        return 1
    missing = [d for d in args.sourmash_db if not os.path.exists(d)]
    if missing:
        log.error(f'sourmash database(s) not found: {missing}')
        return 1

    base = os.path.join(args.input, args.basename)
    regions = read_ins_regions(base + '.ins_regions.tsv') + read_anomalous_windows(base + '.composition.tsv')
    if not regions:
        log.warning('No regions of interest found (.ins_regions.tsv / anomalous .composition.tsv). '
                    'Run parse with --emit_ins_regions and/or --composition_scan first.')
        return 0
    merged = merge_regions(regions, gap=args.merge_gap)
    log.info(f'{len(regions)} ROI(s) -> {len(merged)} merged region(s) to classify')

    from Bio import SeqIO
    query_index = {rec.id: str(rec.seq) for rec in SeqIO.parse(args.query, 'fasta')}

    try:
        results = classify_regions(merged, query_index, args.sourmash_db,
                                   ksize=args.ksize, scaled=args.scaled, min_len=args.min_region_len)
    except RuntimeError as exc:
        log.error(str(exc))
        return 1
    host_tokens = _host_tokens(base + '.query.tsv')
    out_path = args.output or (base + '.region_taxonomy.tsv')
    write_results(results, host_tokens, out_path)
    n_class = sum(1 for r in results if r.get('reason') == 'ok')
    n_tested = sum(1 for r in results if r.get('reason') in ('ok', 'no_match'))
    n_foreign = sum(1 for r in results if is_foreign_to_host(r.get('assigned_taxon', ''), host_tokens) == 'foreign')
    log.info(f'Classified {n_class}/{len(results)} region(s); {n_foreign} foreign to host -> {out_path}')
    n_backfilled = backfill_foreign_regions(base + '.foreign_regions.tsv', results, host_tokens)
    if n_backfilled:
        log.info(f'Back-populated the nucleotide taxon/relation into {n_backfilled} '
                 f'foreign region(s) and re-scored them')
    if n_tested and n_class == 0:
        log.warning('No region matched any database; if this is unexpected, check that '
                    f'--ksize {args.ksize} and --scaled {args.scaled} match the database sketch parameters')
    return 0


if __name__ == '__main__':
    sys.exit(main())
