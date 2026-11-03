import contextlib as _contextlib

### Ovlpranges
def computeOvlpRanges_wIdxs(hit_ranges):
    """Split overlapping ranges into non-overlapping segments.

    inputs: array of ranges, each of the form [start, identifier, end]
    outputs: array of segments with the identifiers active over each segment

    Segments are boundary-to-boundary and SHARE their endpoints, so summing each
    segment's inclusive length double-counts every join; use union_bp to total them.
    """
    events = {}
    for hit_range in hit_ranges:
        start = hit_range[0]
        end = hit_range[-1]
        query = hit_range[1]
        entry_id = hit_range[2]
        
        # init pos
        if not start in events:     events[start] = {'starts':{},'ends':{}}
        if not end in events:     events[end] = {'starts':{},'ends':{}}

        # init query
        if not query in events[start]['starts']:     events[start]['starts'][query] = set()
        if not query in events[end]['ends']:         events[end]['ends'][query] = set()
        
        # add entry
        events[start]['starts'][query].add(entry_id)
        events[end]['ends'][query].add(entry_id)

    ranges = []
    active = {}
    old_active = {}
    for pos in sorted(events):
        old_active = dict(active)
        
        ## update active
        # add query+entry_id from START
        for query in events[pos]['starts']:
            # check if query it doesnt exist, then start
            if not query in active:      active[query] = set()
            # add all query entries
            active[query].update(events[pos]['starts'][query])
          
        # remove query+entry_id from END
        remove_list = set()
        for query in events[pos]['ends']:
            # remove end count
            active[query].difference_update(events[pos]['ends'][query])
            # check if empty, then add to remove list
            if not active[query]:
                remove_list.add(query)
                
        # remove empty entries
        for query in remove_list:
            del active[query]
        
        ## handle range
        #check if start new range
        if not old_active:
            ranges.append([pos,{},None])
            for query in active:
                for entry_id in active[query]:
                    if not query in ranges[-1][1]:      ranges[-1][1][query] = set()
                    ranges[-1][1][query].add(entry_id)
            
        #check if close old range
        if (not active) and old_active:
            ranges[-1][-1] = pos

        #check if close old + start new (tts overlap change)          
        if active and old_active and set(old_active) != set(active):
            ranges[-1][-1] = pos #close old
            ranges.append([pos,{},None])
            for query in active:
                for entry_id in active[query]:
                    if not query in ranges[-1][1]:      ranges[-1][1][query] = set()
                    ranges[-1][1][query].add(entry_id)
        
    return ranges

### get overlap between two input ranges
def getRangeOvlp(range1: list, range2: list) -> int:
    num_bp_ovlp =-( ( max([range1[-1],range2[-1]]) - min(range1[0],range2[0]) ) - ( (range1[-1]-range1[0]) + (range2[-1]-range2[0]) ) )
    return num_bp_ovlp #Return: positive vals = numBPovlp. Neg vals: Distance ranges are apart

### Inclusive base-pair length of a set of possibly-overlapping ranges
def union_bp(ranges) -> int:
    """Total bp covered by `ranges`, counting shared positions once.

    Ranges are 1-based inclusive `(start, end)` pairs (any iterable whose first
    and last elements are the bounds). Segments that merely touch -- sharing an
    endpoint -- are one continuous stretch, which is the usual case here:
    computeOvlpRanges_wIdxs emits boundary-to-boundary segments, so
    [(0,10),(10,20),(20,30)] is the single stretch 0..30 = 31 bp, not three
    stretches of 11. Summing `end-start+1` per segment instead over-counts by one
    per join and can report more assigned sequence than the contig contains."""
    spans = sorted((min(r[0], r[-1]), max(r[0], r[-1])) for r in ranges)
    if not spans:
        return 0
    total = 0
    cur_start, cur_end = spans[0]
    for start, end in spans[1:]:
        if start <= cur_end:                 # overlapping or touching
            cur_end = max(cur_end, end)
        else:
            total += cur_end - cur_start + 1
            cur_start, cur_end = start, end
    return total + cur_end - cur_start + 1


### Merged, searchable interval sets
def merge_intervals(ranges) -> list[tuple[int, int]]:
    """Merge (start, end) pairs into a sorted list of non-overlapping intervals."""
    spans = sorted((min(r[0], r[-1]), max(r[0], r[-1])) for r in ranges)
    merged: list[tuple[int, int]] = []
    for start, end in spans:
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def interval_ends(merged: list[tuple[int, int]]) -> list[int]:
    """The end coordinates of a merged interval list, for overlaps_any: compute
    once per set, not once per probe."""
    return [m[1] for m in merged]


def overlaps_any(merged: list[tuple[int, int]], start: int, end: int, ends=None) -> bool:
    """Whether [start, end] overlaps any interval in a merged, sorted list.

    O(log n) via bisect when the caller passes `ends` (interval_ends(merged))
    computed once; without it the end list is rebuilt per call, which made the
    documented bisect an O(n) scan in disguise -- every composition window
    against every protein hit on a contig was still quadratic."""
    import bisect
    if not merged:
        return False
    if ends is None:
        ends = interval_ends(merged)
    # first interval whose END is >= start
    i = bisect.bisect_left(ends, start)
    return i < len(merged) and merged[i][0] <= end


### dict-init
def init(inp_dict,key,value):
    if not key in inp_dict:     inp_dict[key] = value

### Open a text file, transparently decompressing gzip by extension
@_contextlib.contextmanager
def atomic_write(path, mode='w', **kwargs):
    """Write `path` through a temporary file in the same directory and move it
    into place on success. A crash or exception mid-write leaves no partial
    file at `path` (a truncated TSV would otherwise be read as complete by a
    later `report` or `classify`), and the temporary file is removed.
    `os.replace` is atomic on POSIX for a same-filesystem rename."""
    tmp = f'{path}.tmp.{_os.getpid()}'
    fo = open(tmp, mode, **kwargs)
    try:
        yield fo
        fo.close()
        _os.replace(tmp, path)
    except BaseException:
        fo.close()
        try:
            _os.remove(tmp)
        except OSError:
            pass
        raise


def open_maybe_gzip(path):
    """Open a file for text reading, using gzip when the path ends in .gz."""
    import gzip
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path, 'r')


def is_gzip_file(path):
    """Whether a file starts with the gzip magic bytes (its name aside)."""
    try:
        with open(path, 'rb') as fo:
            return fo.read(2) == b'\x1f\x8b'
    except OSError:
        return False


def check_gzip_complete(path):
    """Return None if `path` is not gzip or decompresses to its end-of-stream marker,
    else a message describing the problem. Tools such as DIAMOND stop silently at the
    end of a truncated archive, so an interrupted download would otherwise yield a
    partial reference with a zero exit status."""
    import gzip
    import zlib
    if not is_gzip_file(path):
        return None
    try:
        with gzip.open(path, 'rb') as fo:
            while fo.read(1 << 20):
                pass
    except EOFError:
        return (f'{path} is a truncated gzip archive (it ends before the end-of-stream '
                'marker); the download or copy is probably incomplete')
    except (OSError, zlib.error) as exc:
        return f'{path} is a corrupt gzip archive: {exc}'
    return None


def gzip_in_place(path):
    """Compress `path` with gzip unless it already is gzip, atomically. Writers
    whose output name ends in .gz call this so the file matches its name: every
    reader decides by suffix (open_maybe_gzip), so a plain-text `x.blast.gz`
    failed with BadGzipFile one stage later."""
    import gzip
    import shutil
    if is_gzip_file(path):
        return
    tmp = f'{path}.tmp.{_os.getpid()}'
    try:
        with open(path, 'rb') as src, gzip.open(tmp, 'wb') as dst:
            shutil.copyfileobj(src, dst)
        _os.replace(tmp, path)
    except BaseException:
        try:
            _os.remove(tmp)
        except OSError:
            pass
        raise


def iter_fasta_records(path):
    """Yield Bio.SeqIO records from a FASTA that may be gzipped (by extension).

    `align` has always accepted a `.fasta.gz` query (DIAMOND reads it, and its
    own reader decompresses), but `screen` and `parse --query` opened the path
    in text mode and died with a UnicodeDecodeError -- in `screen` only after
    the whole fast pass had run. One reader for every FASTA the package opens."""
    from Bio import SeqIO
    with open_maybe_gzip(path) as fo:
        yield from SeqIO.parse(fo, 'fasta')


def read_ins_regions(path):
    """Regions of interest emitted by `parse --emit_ins_regions`.

    Returns [(contig, start, end), ...]; an absent file is an empty list, so a
    caller need not check first. One reader for a format parse writes and both
    screen and classify consume -- they previously had separate copies that
    disagreed on missing-file handling."""
    import os
    regions = []
    if not os.path.exists(path):
        return regions
    with open(path) as fo:
        fo.readline()   # header
        for line in fo:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 3:
                continue
            try:
                regions.append((fields[0], int(fields[1]), int(fields[2])))
            except ValueError:
                continue
    return regions


### Read a TSV with a header row into a list of dict rows
def read_tsv(path):
    """Read a tab-separated file with a header row into a list of dicts.

    Returns [] when the file is missing (so callers can treat an absent optional
    output as empty). Short rows are padded with '' rather than None, so a
    downstream `row.get(col)` never returns None for a truncated line."""
    import csv
    import os
    if not os.path.exists(path):
        return []
    with open(path) as fo:
        return list(csv.DictReader(fo, delimiter='\t', restval=''))

### Resolve a DIAMOND database path, accepting the implicit .dmnd suffix
def resolve_dmnd_path(path):
    """Resolve a DIAMOND database argument to an existing file. DIAMOND appends
    '.dmnd' when the given path lacks the suffix (makedb and blastx both accept
    either form), so accept both here. Returns the existing path, or None."""
    import os
    if os.path.exists(path):
        return path
    candidate = path + '.dmnd'
    if os.path.exists(candidate):
        return candidate
    return None

### Parse a "start-end" coordinate string into an ordered (start, end) tuple
def parse_coords(text):
    """Parse a 'start-end' (or bare 'start') coordinate string into (start, end),
    ordered low-high. Returns None when the string is not parseable."""
    try:
        parts = str(text).split('-')
        start = int(parts[0])
        end = int(parts[-1])
        return min(start, end), max(start, end)
    except (ValueError, IndexError):
        return None

### Statistical constants and calibration
# Single source of truth for the scoring thresholds and weights that were
# previously scattered as inline magic numbers. Defaults below are the documented
# fallbacks; `alienist calibrate` may overwrite them via _calibration.json (loaded
# once at import). Each value carries a short rationale.
import json as _json
import math as _math
import sys as _sys
import os as _os

_STAT_DEFAULTS = {
    # insertion_confidence linear blend (weights renormalised over present signals)
    'confidence_weight_taxonomy': 0.45,      # taxonomic separation of host vs donor
    'confidence_weight_composition': 0.30,   # GC + tetranucleotide deviation
    'confidence_weight_quality': 0.25,       # identity to + coverage of the donor
    'confidence_high': 0.66,                 # score >= -> 'high'
    'confidence_medium': 0.40,               # score >= -> 'medium', else 'low'
    'gc_deviation_saturate': 0.15,           # |GC dev| at which the GC signal saturates to 1
    'gc_deviation_suspect': 0.10,            # |GC dev| flagging a within-threshold "suspect"
    'tetra_z_saturate': 3.0,                 # |tetra z| at which the tetranucleotide signal saturates to 1
    # organism assignment confidence (median identity of the winning call)
    'assignment_high_identity': 95.0,        # median identity >= -> 'high'
    'assignment_medium_identity': 85.0,      # median identity >= -> 'medium', else 'low'
    # composition anomaly scan
    'composition_window': 5000,
    'composition_step': 2500,
    'composition_min_windows': 6,            # too few windows to estimate a background
    'composition_fdr': 0.05,                 # Benjamini-Hochberg q-value cutoff
    'composition_zthreshold': None,          # optional additional |z| requirement (off by default:
                                             # as an OR-gate it bypassed the FDR control, passing
                                             # ~1% of windows by chance regardless of q-value)
    'composition_local_span': 50000,         # +/- flank (bp) for background='local' (SigHunt-style)
    'composition_max_n': 0.5,                # windows with > this N-fraction are excluded (assembly gaps)
    # minimum insert length (bp) below which tetranucleotide signals are too noisy
    'tetra_min_length': 1000,
    # minimum host sequence (bp, the contig minus the insert) for an insert's GC
    # deviation to be computed: a native 2 kb insert reads |deviation| >= 0.10
    # against 80 bp of host 7.8% of the time, 200 bp 0.76%, 400 bp 0.03%
    'gc_min_host_length': 400,
    # minimum flanking direct-repeat length (bp) for a target-site duplication to
    # count as region evidence (the `tsd` column and `region_tsd_bonus`). Shorter
    # repeats are still reported in `.ins.tsv` (`flank_direct_repeat`) but carry
    # no bonus: on real bacterial DNA a 3 bp flanking repeat arises by chance in
    # about 1 insert in 40, 4 bp in 1 in 120, 5 bp in 1 in 380 (measured over
    # 380,000 random spans of the calibration-benchmark genomes).
    'tsd_min_length': 5,
    # unified foreign-region caller (regions.py): the primary blend renormalises
    # taxonomy + composition; mobility and nucleotide-taxonomy add bounded bonuses
    # so a corroborating-only signal cannot on its own reach a high call.
    'region_weight_taxonomy': 0.6,     # host-vs-donor taxonomic separation (damped by host confidence)
    'region_weight_composition': 0.4,  # GC / tetranucleotide window z of the region
    'region_mobility_bonus': 0.15,     # additive bonus when a mobility gene / element overlaps
    'region_nucleotide_bonus': 0.20,   # additive bonus when the nucleotide layer calls it foreign-to-host
    'region_tsd_bonus': 0.10,          # additive bonus when a target-site duplication flanks the region
    'region_high': 0.60,               # fused score >= -> 'high'
    'region_medium': 0.35,             # fused score >= -> 'medium', else 'low'
    # a compositional anomaly with no taxonomic / protein corroboration is a weak,
    # high-recall signal (real genomes have plenty of natural GC/tetranucleotide
    # variation), so it is capped below the 'high' threshold: it can be a 'medium'
    # candidate but not a confident foreign call on its own.
    'region_composition_only_cap': 0.55,
}


def _calibration_overlay_path():
    """The user-level calibration overlay: $ALIENIST_CALIBRATION if set, else
    ~/.config/alienist/calibration.json. Lets `calibrate --write_calibration` work
    on read-only (site-packages/container) installs without touching the package."""
    env = _os.environ.get('ALIENIST_CALIBRATION')
    if env:
        return env
    return _os.path.join(_os.path.expanduser('~'), '.config', 'alienist', 'calibration.json')


# Keys that may be set by a calibration file but are not scoring parameters.
_CALIBRATION_META_KEYS = ('_provenance',)


def validate_calibration(values):
    """Sanity-check a complete parameter dict (defaults overlaid with a
    calibration). Returns a list of (key, message) problems; empty when sound.

    The checks are the ones whose violation produces silently wrong scores rather
    than an error: a zero or negative weight sum divides by zero in
    `insertion_confidence`, a saturate of zero does the same, and a 'medium'
    threshold above 'high' makes the label ordering meaningless."""
    problems = []
    def num(key):
        v = values.get(key)
        return v if isinstance(v, (int, float)) and not isinstance(v, bool) else None
    for key in ('confidence_weight_taxonomy', 'confidence_weight_composition',
                'confidence_weight_quality', 'region_weight_taxonomy',
                'region_weight_composition', 'region_mobility_bonus',
                'region_nucleotide_bonus', 'region_tsd_bonus'):
        v = num(key)
        if v is not None and v < 0:
            problems.append((key, f'must be >= 0, got {v}'))
    for group in (('confidence_weight_taxonomy', 'confidence_weight_composition', 'confidence_weight_quality'),
                  ('region_weight_taxonomy', 'region_weight_composition')):
        total = sum(num(k) or 0 for k in group)
        if total <= 0:
            problems.append((group[0], f'weights {", ".join(group)} sum to {total}; at least one must be > 0'))
    for key in ('gc_deviation_saturate', 'tetra_z_saturate', 'composition_window',
                'composition_step', 'composition_local_span'):
        v = num(key)
        if v is not None and v <= 0:
            problems.append((key, f'must be > 0, got {v}'))
    for key in ('tetra_min_length', 'composition_min_windows', 'gc_deviation_suspect',
                'gc_min_host_length'):
        v = num(key)
        if v is not None and v < 0:
            problems.append((key, f'must be >= 0, got {v}'))
    v = num('tsd_min_length')
    if v is not None and v < 2:
        problems.append(('tsd_min_length', f'must be >= 2, got {v}'))
    fdr = num('composition_fdr')
    if fdr is not None and not (0 < fdr <= 1):
        problems.append(('composition_fdr', f'must be in (0, 1], got {fdr}'))
    for lo, hi in (('confidence_medium', 'confidence_high'),
                   ('region_medium', 'region_high'),
                   ('assignment_medium_identity', 'assignment_high_identity')):
        a, b = num(lo), num(hi)
        if a is not None and b is not None and a > b:
            problems.append((lo, f'{lo} ({a}) must not exceed {hi} ({b})'))
    for key in ('confidence_medium', 'confidence_high', 'region_medium', 'region_high',
                'region_composition_only_cap'):
        v = num(key)
        if v is not None and not (0 <= v <= 1):
            problems.append((key, f'must be in [0, 1], got {v}'))
    return problems


def _load_calibration():
    """Overlay calibrated values onto the defaults: first the packaged
    alienist/_calibration.json, then the user-level overlay (see
    _calibration_overlay_path), which wins when both define a key.
    A missing file falls back silently to the documented defaults; a
    present-but-corrupt file warns (rather than silently using defaults), since it
    would otherwise mask a calibration the operator expected to be in effect. The
    non-numeric `_provenance` block is ignored when overlaying. Booleans are
    rejected (a hand-edited "true" would silently become 1), as are NaN and
    infinities, and unknown keys are reported rather than dropped in silence (a
    misspelt parameter would otherwise look applied). After overlaying, the
    combined values are sanity-checked (see validate_calibration) and any key
    that fails is reset to its default with a warning."""
    import sys as _sys
    values = dict(_STAT_DEFAULTS)
    package_path = _os.path.join(_os.path.dirname(__file__), '_calibration.json')
    for path in (package_path, _calibration_overlay_path()):
        if not _os.path.exists(path):
            continue
        try:
            with open(path) as fh:
                loaded = _json.load(fh)
        except (OSError, ValueError) as exc:
            print(f'[WARNING] could not read calibration {path} ({exc}); ignoring it',
                  file=_sys.stderr)
            continue
        if not isinstance(loaded, dict):
            print(f'[WARNING] calibration {path} is not a JSON object; ignoring it',
                  file=_sys.stderr)
            continue
        for key, val in loaded.items():
            if key in _CALIBRATION_META_KEYS:
                continue
            if key not in values:
                print(f'[WARNING] calibration {path}: unknown parameter {key!r} ignored',
                      file=_sys.stderr)
                continue
            if not isinstance(val, (int, float)) or isinstance(val, bool) or not _math.isfinite(val):
                print(f'[WARNING] calibration {path}: {key} = {val!r} is not a finite number; ignored',
                      file=_sys.stderr)
                continue
            values[key] = val
    for key, message in validate_calibration(values):
        print(f'[WARNING] calibration: {message}; {key} reset to default {_STAT_DEFAULTS[key]!r}',
              file=_sys.stderr)
        values[key] = _STAT_DEFAULTS[key]
    return values


STAT_PARAMS = _load_calibration()


def _median(values):
    """Median of a non-empty numeric sequence."""
    s = sorted(values)
    n = len(s)
    mid = n // 2
    if n % 2:
        return s[mid]
    return (s[mid - 1] + s[mid]) / 2.0


def _robust_location_scale(values):
    """(location, scale) of a numeric sequence: median and 1.4826 * MAD. When the
    MAD is exactly zero -- more than half the values identical -- the scale falls
    back to the sample standard deviation and the location to the mean, so a
    genuine outlier is still detected. Both are 0.0 only with no spread at all."""
    med = _median(values)
    scale = 1.4826 * _median([abs(v - med) for v in values])
    # A MAD that is tiny relative to the data is rounding noise too (found by the
    # property test: a spread of 1e-311 gave a z-score that overflowed to inf).
    # Treat it like an exact zero so the fallback below decides.
    if scale <= 1e-9 * max(1.0, abs(med)):
        scale = 0.0
    if scale == 0:
        n = len(values)
        mean = sum(values) / n
        var = sum((v - mean) ** 2 for v in values) / (n - 1) if n > 1 else 0.0
        scale = var ** 0.5
        # Identical values do not always give an exactly zero variance: the mean
        # of four copies of 699051.512... differs from them in the last bit, and
        # that rounding noise became a scale of ~1e-10 that turned the (equally
        # noisy) deviations into z-scores of order 1. Below a relative epsilon
        # the spread is numerical, not real, and the scale is zero. The location
        # then stays at the median, which is exact; the mean of three copies of
        # 3.58e-239 is one ulp off.
        if scale <= 1e-9 * max(1.0, abs(mean)):
            scale = 0.0
        else:
            med = mean
    return med, scale


def _loo_median(sorted_values, removed_pos):
    """Median of a sorted list with the element at `removed_pos` left out, in O(1)."""
    m = len(sorted_values) - 1
    mid = m // 2

    def at(j):
        return sorted_values[j] if j < removed_pos else sorted_values[j + 1]

    if m % 2:
        return at(mid)
    return (at(mid - 1) + at(mid)) / 2.0


def _robust_z(values):
    """Leave-one-out robust z-scores via median / MAD.

    For each element the location (median) and scale (MAD) are estimated from the
    *other* values, so a strong outlier cannot deflate its own score. MAD is scaled
    by 1.4826 to be a consistent estimator of the standard deviation under
    normality. When the MAD is exactly zero -- which happens when more than half the
    values are identical (low-entropy/periodic windows) -- it falls back to the
    sample standard deviation of the rest, so a genuine outlier is still detected.
    Returns 0.0 only where both scale estimates are zero (no spread at all).
    """
    n = len(values)
    if n < 2:
        return [0.0] * n
    # O(n log n) rather than O(n^2 log n): the leave-one-out median of a sorted
    # array is read off in O(1) once the removed element's sorted position is
    # known, and it takes at most three distinct values (the removed element is
    # below, inside or above the middle), so the absolute deviations are sorted
    # once per distinct median and the leave-one-out MAD is read off the same
    # way. Recomputing both from scratch per element cost 21 s at 8,000 windows
    # (a 20 Mb assembly at the default step) and a day at 1 Gb. The arithmetic is
    # the same expressions as _robust_location_scale, so the values are identical.
    order = sorted(range(n), key=lambda i: values[i])
    s = [values[i] for i in order]
    pos = [0] * n
    for p, i in enumerate(order):
        pos[i] = p
    dev_cache = {}   # leave-one-out median -> (sorted |v - med| of all values, positions)
    zs = []
    for i in range(n):
        med = _loo_median(s, pos[i])
        cached = dev_cache.get(med)
        if cached is None:
            devs = [abs(v - med) for v in values]
            dorder = sorted(range(n), key=lambda k: devs[k])
            dpos = [0] * n
            for q, k in enumerate(dorder):
                dpos[k] = q
            cached = dev_cache[med] = ([devs[k] for k in dorder], dpos)
        ds, dpos = cached
        scale = 1.4826 * _loo_median(ds, dpos[i])
        if scale <= 1e-9 * max(1.0, abs(med)):
            # a zero (or rounding-noise) MAD: the standard-deviation fallback,
            # computed exactly as _robust_location_scale does. Rare (more than
            # half the other values identical), so its O(n) cost is immaterial.
            med, scale = _robust_location_scale(values[:i] + values[i+1:])
        if scale == 0:
            zs.append(0.0)
            continue
        z = (values[i] - med) / scale
        # a deviation of 1e308 over a scale of 1e-8 overflows the division; an
        # "infinitely anomalous" window is reported with the largest finite z,
        # whose p-value is 0 either way
        if _math.isinf(z):
            z = _math.copysign(_sys.float_info.max, z)
        zs.append(z)
    return zs


def _two_sided_p(z):
    """Two-sided p-value of a z-score under the standard normal."""
    return _math.erfc(abs(z) / _math.sqrt(2.0))


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR q-values for a list of p-values (input order preserved).

    Standard step-up procedure with monotone enforcement; q-values are clamped to
    [0, 1]. Note: the windows of a sliding scan overlap, so the p-values are
    autocorrelated and the resulting FDR control is approximate, not exact.
    """
    n = len(pvalues)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvalues[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        val = pvalues[i] * n / (rank + 1)
        prev = min(prev, val)
        q[i] = max(0.0, min(prev, 1.0))
    return q


### Mobility-element (HGT machinery) classifier
# Genomic islands and other horizontally transferred elements carry the machinery
# that mobilised them -- integrases, transposases, recombinases, IS elements, phage
# and conjugation genes. IslandPath-DIMOB and GIHunter use exactly this signal:
# a compositional/positional anomaly that ALSO contains a mobility gene is a far
# stronger genomic-island call (IslandPath-DIMOB reaches ~87% precision this way).
# We match the donor/host protein description (UniProt DE / UniRef cluster name).
_MOBILITY_PATTERNS = [
    ('integrase',    ('integrase', 'tyrosine recombinase', 'serine recombinase', 'xerc', 'xerd')),
    ('transposase',  ('transposase', 'transposon', 'is element', 'insertion sequence', 'is3 ', 'is5 ', 'is30')),
    ('recombinase',  ('recombinase', 'resolvase', 'invertase')),
    ('phage',        ('phage', 'prophage', 'capsid', 'tail fiber', 'portal protein', 'terminase')),
    ('conjugation',  ('conjugal', 'conjugative', 'relaxase', 'mobilization', 'mobilisation',
                      'type iv secretion', 'tra protein', 'pilus assembly')),
]


def mobility_evidence(text):
    """Classify a protein description as mobility/HGT machinery.

    Returns the first matching category in {'integrase','transposase','recombinase',
    'phage','conjugation'} or '' when the text shows no mobility signal. Matching is
    case-insensitive substring over a curated vocabulary (the kind of element that
    mobilises genomic islands). Empty/None input -> ''.
    """
    if not text:
        return ''
    low = str(text).lower()
    for category, needles in _MOBILITY_PATTERNS:
        for needle in needles:
            if needle in low:
                return category
    return ''


### Target-site duplication (structural mobile-element signal)
def flanking_direct_repeat(sequence, ins_start, ins_end, min_len=3, max_len=12):
    """Length of the direct repeat immediately flanking an insertion, or 0.

    A transposon / IS element duplicates a short target site on insertion, so the
    inserted block is flanked by identical direct repeats (a target-site duplication,
    TSD). Given the host contig `sequence` and the insertion's 1-based inclusive query
    span [ins_start, ins_end], this returns the length of the longest exact direct
    repeat (between min_len and max_len bp; TSDs are typically 2-12 bp) shared by the
    sequence immediately 5' and 3' of the insertion, or 0 when there is none.

    Two false-positive guards: single-base (homopolymer) repeats are rejected, and a
    "repeat" that is merely periodic background continuing into the element (the flank
    equals the element's leading bases, as in a tandem-repeat region) is rejected -- a
    real TSD boundary has different element sequence adjacent to the duplicated site.
    Pure/testable. The length is reported as is in `.ins.tsv`; only a repeat of at
    least STAT_PARAMS['tsd_min_length'] bp (see `tsd_supported`) is passed to the
    region caller as evidence, since short repeats are common by chance."""
    seq = str(sequence).upper()
    n = len(seq)
    left_end = ins_start - 1          # element occupies 0-based [left_end, ins_end)
    if left_end < 0 or ins_end > n:
        return 0
    for k in range(max_len, min_len - 1, -1):
        if left_end - k < 0 or ins_end + k > n:
            continue
        left = seq[left_end - k:left_end]
        right = seq[ins_end:ins_end + k]
        if left != right or len(set(left)) < 2:
            continue
        # reject periodic background: if the element's leading (or trailing) k bases equal
        # the flanking repeat, the sequence just continues a period and this is not a TSD
        elem_lead = seq[left_end:left_end + k]
        elem_tail = seq[ins_end - k:ins_end]
        if elem_lead == left or elem_tail == right:
            continue
        return k
    return 0


def tsd_supported(repeat_len, params=None):
    """True when a flanking direct repeat is long enough to count as a target-site
    duplication for the region caller (repeat_len >= STAT_PARAMS['tsd_min_length']).
    Accepts the `.ins.tsv` value as written ('' or an int)."""
    P = params if params is not None else STAT_PARAMS
    try:
        return int(repeat_len) >= P['tsd_min_length']
    except (TypeError, ValueError):
        return False


### Codon-usage bias (a synonymous-codon HGT signal, complementary to GC/tetranucleotide)
_CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}
# amino acid -> its synonymous sense codons (families with >1 codon carry the usage signal)
_SYNONYMOUS: dict[str, list[str]] = {}
for _c, _aa in _CODON_TABLE.items():
    if _aa != '*':
        _SYNONYMOUS.setdefault(_aa, []).append(_c)

_REVCOMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def revcomp(dna):
    """Reverse complement of a DNA string (non-ACGT bases map to themselves-ish via the
    table, leaving unknown characters unchanged)."""
    return str(dna).translate(_REVCOMP)[::-1]


def codon_counts(dna):
    """Count in-frame sense codons of a DNA string (read as triplets from position 0).
    Stop codons and any triplet containing a non-ACGT base are skipped. Returns a dict
    codon -> count."""
    seq = str(dna).upper()
    counts = {}
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = _CODON_TABLE.get(codon)
        if aa is None or aa == '*':
            continue
        counts[codon] = counts.get(codon, 0) + 1
    return counts


def codon_usage_distance(insert_counts, reference_counts, min_codons=60):
    """Synonymous codon-usage distance in [0, 1] between an insert and a reference, or
    None when the insert has too few codons to estimate (`min_codons`).

    For each amino acid with a synonymous choice, this compares the insert's and the
    reference's conditional codon distributions (frequencies within the AA's family) via
    total-variation distance, and averages them weighted by the insert's usage of that
    amino acid. It therefore isolates *codon preference* from amino-acid composition (which
    GC / tetranucleotide already capture), so a horizontally-transferred gene translated
    with a different codon bias than the host stands out. 0 = identical usage."""
    total_insert = sum(insert_counts.values())
    if total_insert < min_codons:
        return None
    dist_sum = 0.0
    weight_sum = 0.0
    for _aa, codons in _SYNONYMOUS.items():
        if len(codons) < 2:
            continue
        ins_total = sum(insert_counts.get(c, 0) for c in codons)
        ref_total = sum(reference_counts.get(c, 0) for c in codons)
        if ins_total == 0 or ref_total == 0:
            continue
        tv = 0.5 * sum(abs(insert_counts.get(c, 0) / ins_total - reference_counts.get(c, 0) / ref_total)
                       for c in codons)
        dist_sum += tv * ins_total
        weight_sum += ins_total
    if weight_sum == 0:
        return None
    return round(dist_sum / weight_sum, 4)


### GC content
def unambiguous_length(sequence):
    """Number of non-N bases in a nucleotide sequence (the GC denominator)."""
    seq = str(sequence).upper()
    return len(seq) - seq.count('N')


def gc_content(sequence):
    """Compute GC fraction of a nucleotide sequence. Ambiguous bases (N) are excluded."""
    seq = str(sequence).upper()
    gc = seq.count('G') + seq.count('C')
    total = len(seq) - seq.count('N')
    if total == 0:
        return 0.0
    return round(gc / total, 4)

### Call insertions/deletions from a gapped pairwise alignment
def get_seq2_content_ranges_in_seq1_gaps(seq1,seq2,msa_base_coord=0,seq1_base_coord=0,seq2_base_coord=0,seq2_step=3):
    """Report ranges where gaps exist in seq1 and sequence exists in seq2.
    Call insertions into reference (seq1) of query (seq2).
    Call deletions by swapping: input query as seq1 and reference as seq2.
    Returns coordinates as (1) MSA-positions, (2) seq1/seq2 coordinates adjusted to base_coord.

    Each range's dict also carries drift-free content coordinates of the seq2 content in
    seq2's OWN frame: content_start/content_end (1-based inclusive). These are derived from
    the number of seq2 units actually consumed (not the MSA column index), so an upstream
    gap in seq2 does not shift them, and they are scaled by seq2_step (3 for a nucleotide
    query, 1 for an amino-acid reference) with seq2_base_coord as the 1-based HSP start.
    Pure function (no external state) so it can be unit-tested in isolation."""
    seq2_gap_content_ranges = []
    seq1_realpos = 0
    seq2_realpos = 0
    for enum,(nucl1,nucl2) in enumerate(zip(seq1,seq2)):
        pos = enum*3
        if nucl1 != '-': seq1_realpos += 3
        if nucl2 != '-': seq2_realpos += 3
        if nucl1 == '-':
            if seq2_gap_content_ranges and (seq2_gap_content_ranges[-1][-1]+3) == pos:
                seq2_gap_content_ranges[-1][-1] = pos
                seq2_gap_content_ranges[-1][1]['seq1_end'] = seq1_realpos
                seq2_gap_content_ranges[-1][1]['seq2_end'] = seq2_realpos
            else:
                seq2_gap_content_ranges.append([pos, {'seq1_start':seq1_realpos,'seq1_end':seq1_realpos,
                                                      'seq2_start':seq2_realpos,'seq2_end':seq2_realpos}, pos])
    seq2_gap_content_ranges_coord_adjusted = []
    for rangee in seq2_gap_content_ranges:
        # drift-free content coordinates in seq2's own frame, computed from the number of
        # seq2 units consumed (realpos, tracked at x3) rather than the MSA column index.
        units_first = rangee[1]['seq2_start'] // 3
        units_last = rangee[1]['seq2_end'] // 3
        rangee[1]['content_start'] = seq2_base_coord + (units_first - 1) * seq2_step
        rangee[1]['content_end'] = seq2_base_coord + units_last * seq2_step - 1
        rangee_adjusted = [rangee[0]+msa_base_coord, rangee[1], rangee[-1]+msa_base_coord+2]
        # unconditional: `if seq1_base_coord:` skipped the +2 end adjustment for a
        # base coordinate of 0, so base-0 output disagreed with base-1 output by
        # more than the base shift
        rangee_adjusted[1]['seq1_start'] = rangee[1]['seq1_start']+seq1_base_coord
        rangee_adjusted[1]['seq1_end'] = rangee[1]['seq1_end']+seq1_base_coord
        if rangee_adjusted[1]['seq1_end'] != rangee_adjusted[1]['seq1_start']:      rangee_adjusted[1]['seq1_end'] += 2
        rangee_adjusted[1]['seq2_start'] = rangee[1]['seq2_start']+seq2_base_coord
        rangee_adjusted[1]['seq2_end'] = rangee[1]['seq2_end']+seq2_base_coord+2
        seq2_gap_content_ranges_coord_adjusted.append(rangee_adjusted)
    return seq2_gap_content_ranges_coord_adjusted

### Two-pass support: extract query sub-regions and remap their alignment coordinates
def extract_regions(sequences, regions, padding=0):
    """Extract sub-sequences for a list of (contig, start, end) regions.

    Coordinates are 1-based and inclusive (matching DIAMOND/parse query coordinates).
    Returns:
      records:   list of (header, subsequence_str) ready to be written as FASTA
      origin_map: dict header -> {'contig': contig, 'offset': extract_start_0based}
                  where a 1-based position p inside the sub-sequence maps back to
                  original 1-based coordinate (offset + p).
    Regions whose contig is absent from `sequences` are skipped. Padding (bp) adds
    flanking context, clamped to sequence bounds."""
    records = []
    origin_map = {}
    for i, (contig, start, end) in enumerate(regions):
        if contig not in sequences:
            continue
        seq = str(sequences[contig])
        a = max(0, (start - 1) - padding)        # 0-based extract start
        b = min(len(seq), end + padding)          # 0-based extract end (exclusive)
        if b <= a:
            continue
        header = f'region{i}'
        records.append((header, seq[a:b]))
        origin_map[header] = {'contig': contig, 'offset': a}
    return records, origin_map


def remap_blast_coordinates(rows, origin_map):
    """Rewrite blast rows produced by aligning extracted regions back to original contigs.

    Each row is a list of DIAMOND outfmt-6 fields (qseqid at index 0, qstart at 6,
    qend at 7). The query name is an extracted-region header; this restores the
    original contig name and shifts query coordinates by the region offset.
    Rows whose qseqid is not in origin_map are dropped (defensive)."""
    remapped = []
    for row in rows:
        header = row[0]
        if header not in origin_map:
            continue
        origin = origin_map[header]
        new_row = list(row)
        new_row[0] = origin['contig']
        new_row[6] = str(int(row[6]) + origin['offset'])
        new_row[7] = str(int(row[7]) + origin['offset'])
        remapped.append(new_row)
    return remapped

def iter_query_positions(qseq, rseq, qstart, step=3):
    """Walk a gapped alignment column by column, yielding (query_position,
    reference_char, query_char).

    The query position advances by `step` only on columns where the query has
    content (not '-'), so it stays drift-free through query gaps -- unlike the
    arithmetic `qstart + column*step`, which shifts by one step for every
    upstream query gap. A query-gap column is reported at the position of the
    next query base. Pure/testable."""
    qpos = qstart
    for rchar, qchar in zip(rseq, qseq):
        yield qpos, rchar, qchar
        if qchar != '-':
            qpos += step


def dedupe_tiled_hits(rows, overlap_frac=0.5):
    """De-duplicate alignments remapped from overlapping tiles.

    The same gene found in two adjacent tiles yields two HSPs whose boundaries can
    differ by a few residues, so an exact-tuple comparison keeps both and the hit is
    double-counted downstream (assigned-bp totals and per-taxid hit counts). Two
    rows with the same (qseqid, sseqid) whose query spans overlap by at least
    overlap_frac of the shorter span are treated as the same hit; the higher
    bitscore (then the longer span) is kept. Rows are DIAMOND outfmt-6 field lists
    (qseqid 0, sseqid 1, qstart 6, qend 7, bitscore 11). Pure/deterministic.

    Each cluster keeps a FROZEN anchor span, fixed when the cluster is created and
    never rewritten by the rows that join it, and a new row is tested against every
    cluster rather than the first one it happens to touch. Both properties matter:
    an anchor that moved to follow the winning row let a cluster walk along the
    contig, so a chain of overlapping HSPs (a tandem paralog array, or a repeat
    family hit across several tiles) collapsed into one row and real loci were
    deleted -- while the same two end HSPs on their own were correctly kept.

    Rows are grouped in a deterministic order before clustering, so the result does
    not depend on the order DIAMOND happened to report them in.

    Single-pass by contract: the representative kept for a cluster is the
    best-scoring member, which may extend beyond its own anchor, so feeding the
    output back in can cluster differently. That is deliberate -- keeping the better
    alignment is worth more than a fixed point, and the alternative (anchoring on
    whichever HSP came first) would discard the better one. Callers apply this once,
    to the rows remapped from tiles."""
    by_group = {}   # (qseqid, sseqid) -> [cluster, ...]
    # sort by start, then by descending bitscore: the anchor of each cluster is
    # then the leftmost (and among equals, best-scoring) HSP, independent of input order
    ordered = sorted(rows, key=lambda r: (r[0], r[1],
                                          min(int(r[6]), int(r[7])), -float(r[11])))
    for row in ordered:
        qs, qe = int(row[6]), int(row[7])
        span = (min(qs, qe), max(qs, qe))
        bits = float(row[11])
        key = (row[0], row[1])
        best_cluster, best_ovlp = None, 0
        for cluster in by_group.get(key, []):
            ks, ke = cluster['anchor']
            ovlp = min(ke, span[1]) - max(ks, span[0]) + 1
            shorter = min(ke - ks + 1, span[1] - span[0] + 1)
            # join the cluster it overlaps MOST, not merely the first match
            if ovlp > 0 and ovlp >= overlap_frac * shorter and ovlp > best_ovlp:
                best_cluster, best_ovlp = cluster, ovlp
        if best_cluster is None:
            by_group.setdefault(key, []).append(
                {'row': row, 'anchor': span, 'span': span, 'bits': bits})
        elif (bits, span[1] - span[0]) > (best_cluster['bits'],
                                          best_cluster['span'][1] - best_cluster['span'][0]):
            # keep the better representative, but leave the anchor where it was
            best_cluster.update({'row': row, 'span': span, 'bits': bits})
    out = []
    for entries in by_group.values():
        out.extend(entry['row'] for entry in entries)
    return out


### Compositional and taxonomic signals for insertion confidence scoring
def _kmer_frequencies(sequence, k=4):
    """Normalised k-mer frequency profile of a nucleotide sequence.
    Only ACGT k-mers are counted (k-mers containing N or other symbols are ignored).
    Returns None if the sequence yields no valid k-mers (too short / ambiguous)."""
    seq = str(sequence).upper()
    counts = {}
    total = 0
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i+k]
        if all(c in 'ACGT' for c in kmer):
            counts[kmer] = counts.get(kmer, 0) + 1
            total += 1
    if total == 0:
        return None
    return {kmer: c / total for kmer, c in counts.items()}


def tetranucleotide_deviation(seq1, seq2, k=4):
    """Compositional distance between two nucleotide sequences from their k-mer
    (default tetranucleotide) frequency profiles. Returns a value in [0, 1]
    (Manhattan distance halved): 0 = identical composition, 1 = no shared k-mers.
    Returns None if either sequence is too short / has no valid k-mers.
    Note: short sequences give noisy estimates; most informative for longer inserts.
    Retained for the sliding-window scan; insertion scoring uses
    tetranucleotide_zscore() which standardises against the host's own variability."""
    f1 = _kmer_frequencies(seq1, k)
    f2 = _kmer_frequencies(seq2, k)
    if f1 is None or f2 is None:
        return None
    keys = set(f1) | set(f2)
    manhattan = sum(abs(f1.get(kmer, 0.0) - f2.get(kmer, 0.0)) for kmer in keys)
    return round(manhattan / 2.0, 4)


def _tud_profile(sequence, k=4):
    """Tetranucleotide usage-deviation profile: observed minus Markov-0 expected
    k-mer frequencies (the standard, length-robust HGT compositional signature).
    Expected frequency of a k-mer is the product of its mononucleotide frequencies.
    Returns a dict kmer->deviation, or None if the sequence yields no valid k-mers."""
    obs = _kmer_frequencies(sequence, k)
    mono = _kmer_frequencies(sequence, 1)
    if obs is None or mono is None:
        return None
    dev = {}
    for kmer in obs:
        exp = 1.0
        for c in kmer:
            exp *= mono.get(c, 0.0)
        dev[kmer] = obs[kmer] - exp
    return dev


def _profile_distance(p1, p2):
    """Half-Manhattan distance between two k-mer/deviation profiles (dicts)."""
    keys = set(p1) | set(p2)
    return sum(abs(p1.get(kmer, 0.0) - p2.get(kmer, 0.0)) for kmer in keys) / 2.0


def tetranucleotide_zscore(insert, host, k=4, chunks_min=8):
    """Standardised compositional atypicality of an insert versus its host contig.

    Both sequences are reduced to a tetranucleotide usage-deviation (TUD) profile
    (observed minus Markov-0 expected k-mer frequencies). The insert's TUD distance
    to the whole-host profile is then expressed as a robust z-score against the
    host's own internal variability: the host is split into insert-sized chunks and
    each chunk's TUD distance to the whole host forms the null (median / MAD scaled
    by 1.4826). Positive = compositionally atypical for this host; ~0 = typical.

    Returns None when the insert is shorter than `tetra_min_length`, or the host is
    too short to yield `chunks_min` chunks to estimate the null (signal too noisy
    to trust). This is the length gate that keeps short inserts out of the score.
    When the host chunks have no spread at all (every chunk-to-host distance
    identical, even after the standard-deviation fallback) the z is 0.0.
    """
    if len(str(insert)) < STAT_PARAMS['tetra_min_length']:
        return None
    host_s = str(host).upper()
    host_prof = _tud_profile(host_s, k)
    ins_prof = _tud_profile(insert, k)
    if host_prof is None or ins_prof is None:
        return None
    win = len(str(insert))
    starts = list(range(0, len(host_s) - win + 1, win))
    if len(starts) < chunks_min:
        return None
    dists = []
    for s in starts:
        cp = _tud_profile(host_s[s:s + win], k)
        if cp is not None:
            dists.append(_profile_distance(cp, host_prof))
    if len(dists) < chunks_min:
        return None
    # same estimator as the composition scan: MAD, with a standard-deviation
    # fallback when the MAD is zero, so an atypical insert on a host whose chunks
    # are mostly identical is still scored rather than returned as 0
    med, scale = _robust_location_scale(dists)
    ins_dist = _profile_distance(ins_prof, host_prof)
    if scale == 0:
        return 0.0
    return round((ins_dist - med) / scale, 3)


def lca_of_lineages(lineages):
    """Lowest common ancestor of root->leaf lineages: their longest common prefix.
    Input: list of lineage lists. Returns the shared prefix list (possibly empty)."""
    lineages = [lin for lin in lineages if lin]
    if not lineages:
        return []
    prefix = list(lineages[0])
    for lin in lineages[1:]:
        shared = []
        for a, b in zip(prefix, lin):
            if a == b:
                shared.append(a)
            else:
                break
        prefix = shared
        if not prefix:
            break
    return prefix


def taxonomic_distance(lineage_a, lineage_b) -> float | None:
    """Distance in [0, 1] between two root->leaf lineages based on where they
    diverge: 0 = identical, ~1 = diverge at the root.

    None means "no evidence" rather than "far apart": an empty lineage, or one
    that is an ancestor of the other (a strict prefix). The second case is a
    donor resolved only to a coarse taxon -- a UniRef50 cluster whose common
    taxon is a phylum, a truncated OC line -- that may well be the host's own
    lineage, unresolved. Scoring it by depth difference (the previous
    `1 - shared/max(len)`) called every such donor distant (0.67 for a phylum
    above a six-rank host), so an unresolved donor was treated as a foreign one.
    Callers drop a None signal and renormalise the remaining weights."""
    if not lineage_a or not lineage_b:
        return None
    shared = 0
    for a, b in zip(lineage_a, lineage_b):
        if a == b:
            shared += 1
        else:
            break
    if shared == min(len(lineage_a), len(lineage_b)):
        # identical, or one is an ancestor of the other
        return 0.0 if len(lineage_a) == len(lineage_b) else None
    return round(1.0 - shared / max(len(lineage_a), len(lineage_b)), 4)


def insertion_confidence(identity, coverage, gc_deviation, tetra_zscore, tax_distance):
    """Combine the available evidence into a foreign-insertion *heuristic evidence
    index* in [0, 1] (NOT a probability) plus a label, the number of contributing
    signals, and which signals contributed.

    Three top-level components, each in [0, 1]:
      - taxonomy:    taxonomic separation of host and inserted protein (tax_distance)
      - composition: GC and tetranucleotide-usage-deviation z of the insert vs host
      - quality:     identification quality (identity to + coverage of the donor)

    Missing data is handled explicitly rather than imputed: any component whose
    inputs are all None is dropped and the remaining weights are renormalised, so a
    sparse-evidence insert is never silently pushed toward a favourable 0.5. Pass
    None for an unavailable input. Returns (score, label, n_signals, evidence) where
    evidence is a comma-joined list of the contributing component names.

    Weights and thresholds come from STAT_PARAMS (calibratable via _calibration.json).
    """
    P = STAT_PARAMS
    components = []  # (weight, value, name)

    if tax_distance is not None:
        components.append((P['confidence_weight_taxonomy'],
                           max(0.0, min(tax_distance, 1.0)), 'taxonomy'))

    # a non-positive saturate (only reachable through a hand-edited calibration
    # that validate_calibration could not repair) makes the signal unusable; it is
    # treated as absent rather than dividing by zero
    comp_sub = []
    if gc_deviation is not None and P['gc_deviation_saturate'] > 0:
        comp_sub.append(min(abs(gc_deviation) / P['gc_deviation_saturate'], 1.0))
    if tetra_zscore is not None and P['tetra_z_saturate'] > 0:
        comp_sub.append(min(abs(tetra_zscore) / P['tetra_z_saturate'], 1.0))
    if comp_sub:
        components.append((P['confidence_weight_composition'],
                           sum(comp_sub) / len(comp_sub), 'composition'))

    if identity is not None:
        # a missing coverage is dropped from the sub-average, not imputed as 0
        # (imputation would contradict the no-imputation contract above and pull
        # a high-identity identification toward 0.5)
        qual_sub = [max(0.0, min(identity / 100.0, 1.0))]
        if coverage is not None:
            qual_sub.append(max(0.0, min(coverage, 1.0)))
        components.append((P['confidence_weight_quality'],
                           sum(qual_sub) / len(qual_sub), 'quality'))

    if not components:
        return 0.0, 'low', 0, ''

    wsum = sum(w for w, _, _ in components)
    if wsum <= 0:
        # every present signal carries zero weight: no evidence can be weighed
        return 0.0, 'low', 0, ''
    score = sum(w * v for w, v, _ in components) / wsum
    score = round(max(0.0, min(score, 1.0)), 4)
    if score >= P['confidence_high']:
        label = 'high'
    elif score >= P['confidence_medium']:
        label = 'medium'
    else:
        label = 'low'
    evidence = ','.join(name for _, _, name in components)
    return score, label, len(components), evidence


### Standalone sliding-window compositional anomaly scan
def _weighted_profile_distance(p1, p2, weights):
    """Half-Manhattan distance between two k-mer profiles, weighted per k-mer.
    weights is a dict kmer->weight (missing -> 1.0). Renormalised so the metric
    stays in [0, 1] when all weights equal 1."""
    keys = set(p1) | set(p2)
    num = sum(weights.get(k, 1.0) * abs(p1.get(k, 0.0) - p2.get(k, 0.0)) for k in keys)
    den = sum(weights.get(k, 1.0) for k in keys) or 1.0
    mean_w = den / len(keys) if keys else 1.0
    return num / (2.0 * mean_w)


def _informative_kmers(profiles):
    """Data-driven TES-lite weights: up-weight k-mers whose frequency varies most
    across the contig's own windows (the discriminative ones), down-weight flat ones.
    Inspired by SigHunt's tetranucleotide quality score but trained on the contig
    itself (no external reference set). Returns dict kmer->weight (mean ~1)."""
    if not profiles:
        return {}
    keys = set()
    for p in profiles:
        keys |= set(p)
    var = {}
    n = len(profiles)
    for k in keys:
        vals = [p.get(k, 0.0) for p in profiles]
        m = sum(vals) / n
        var[k] = sum((v - m) ** 2 for v in vals) / n
    vmax = max(var.values()) if var else 0.0
    if vmax == 0:
        return {k: 1.0 for k in keys}
    # scale variances to a [0.5, 1.5]-ish weight band, mean ~1
    raw = {k: 0.5 + var[k] / vmax for k in keys}
    mean_raw = sum(raw.values()) / len(raw)
    return {k: w / mean_raw for k, w in raw.items()}


def _dias_score(z):
    """SigHunt DIAS-style graded accumulation of one signed z: bins the deviation
    magnitude into +1/+2/+3 bands. A diffuse anomaly accumulates more than max|z|
    captures. Returned signed so direction is preserved for the p-value."""
    a = abs(z)
    pts = (1 if a >= 1.0 else 0) + (1 if a >= 2.0 else 0) + (1 if a >= 3.0 else 0)
    return pts if z >= 0 else -pts


def composition_anomalies(sequence, window=None, step=None, min_windows=None,
                          background='contig', local_span=None, informative=False,
                          score='robust_z', max_n=None):
    """Compute compositional statistics for the sliding windows of a single contig.

    Independent of any protein alignment: slides a window along the contig and
    compares each window's nucleotide composition to a background, robustly z-scoring
    (median / MAD, leave-one-out) two signals across all windows:
      - GC fraction (gc_z)
      - tetranucleotide deviation vs the background profile (tetra_z)
    Each window gets a two-sided p-value combining the two tests (smaller tail,
    Bonferroni x2). The anomalous/q_value decision is made later by fdr_label_windows()
    over the pooled windows of every contig (genome-wide multiple-testing control).

    SigHunt/Alien_hunter-inspired options (all backward compatible; defaults reproduce
    the original whole-contig behaviour):
      - background='local': compare each window to a LOCAL flank of +/-local_span bp
        (default 10x window), excluding the window's own span ("eye-of-the-storm") so
        composition drift along a large chromosome does not wash out local islands.
      - informative=True: weight k-mers by their across-window variance (TES-lite),
        sharpening the signal vs treating all 256 equally.
      - score='dias': use SigHunt's graded accumulative score instead of max|z|.

    Window/step/min_windows default to STAT_PARAMS. Coordinates are 1-based inclusive;
    the final window is anchored to the contig end. Returns a dict:
      {'reason': 'ok'|'too_short'|'too_few_windows', 'windows': [...]}.
    Each window: {start, end, gc, gc_z, tetra_dev, tetra_z, score, p_value}.
    Overlapping windows are autocorrelated, so downstream FDR control is approximate.
    """
    window = STAT_PARAMS['composition_window'] if window is None else window
    step = STAT_PARAMS['composition_step'] if step is None else step
    min_windows = STAT_PARAMS['composition_min_windows'] if min_windows is None else min_windows
    if local_span is None:
        local_span = STAT_PARAMS.get('composition_local_span', window * 10)

    if window < 1 or step < 1:
        raise ValueError(f'composition window and step must be positive (got window={window}, step={step})')

    seq = str(sequence).upper()
    L = len(seq)
    if L < window:
        return {'reason': 'too_short', 'windows': []}

    starts = list(range(0, L - window + 1, step))
    if starts[-1] != L - window:
        starts.append(L - window)
    if len(starts) < min_windows:
        return {'reason': 'too_few_windows', 'windows': []}

    # per-window profiles (computed once)
    win_profiles = [_kmer_frequencies(seq[s:s + window], 4) for s in starts]
    weights = _informative_kmers([p for p in win_profiles if p]) if informative else {}

    def _dist(win_profile, ref_profile):
        if win_profile is None or ref_profile is None:
            return 0.0
        if weights:
            return round(_weighted_profile_distance(win_profile, ref_profile, weights), 4)
        return round(_profile_distance(win_profile, ref_profile), 4)

    rows = []
    if background == 'local':
        # local flank profile per window, excluding the window itself (eye-of-the-storm)
        for i, s in enumerate(starts):
            lo = max(0, s - local_span)
            hi = min(L, s + window + local_span)
            flank = seq[lo:s] + seq[s + window:hi]   # exclude the scored window
            ref = _kmer_frequencies(flank, 4)
            tetra = _dist(win_profiles[i], ref)
            rows.append({'start': s + 1, 'end': s + window,
                         'gc': gc_content(seq[s:s + window]), 'tetra_dev': tetra})
    else:
        whole_profile = _kmer_frequencies(seq, 4)
        for i, s in enumerate(starts):
            tetra = _dist(win_profiles[i], whole_profile)
            rows.append({'start': s + 1, 'end': s + window,
                         'gc': gc_content(seq[s:s + window]), 'tetra_dev': tetra})

    # N-rich (assembly-gap) windows have gc=0.0 and a meaningless tetranucleotide
    # profile; left in they both self-flag as spurious anomalies and distort the
    # median/MAD background for every other window. Exclude them from the background
    # estimate and never flag them.
    max_n = STAT_PARAMS['composition_max_n'] if max_n is None else max_n
    for i, s in enumerate(starts):
        win = seq[s:s + window]
        rows[i]['n_frac'] = round(win.count('N') / window, 4)
    testable = [i for i, r in enumerate(rows) if r['n_frac'] <= max_n]
    gc_z_sub = _robust_z([rows[i]['gc'] for i in testable])
    tetra_z_sub = _robust_z([rows[i]['tetra_dev'] for i in testable])
    gc_z = {i: z for i, z in zip(testable, gc_z_sub)}
    tetra_z = {i: z for i, z in zip(testable, tetra_z_sub)}
    for i, r in enumerate(rows):
        if i not in gc_z:
            # too many Ns to estimate composition -> not anomalous, not part of background
            r['gc_z'] = 0.0
            r['tetra_z'] = 0.0
            r['score'] = 0.0
            r['p_value'] = 1.0
            r['reason'] = 'too_many_n'
            continue
        gz, tz = gc_z[i], tetra_z[i]
        r['gc_z'] = round(gz, 3)
        r['tetra_z'] = round(tz, 3)
        if score == 'dias':
            # accumulative score; p-value from the equivalent z (score/3 * max|z| band)
            sc = max(abs(_dias_score(gz)), abs(_dias_score(tz)))
            r['score'] = round(float(sc), 3)
            r['p_value'] = min(1.0, 2.0 * min(_two_sided_p(gz), _two_sided_p(tz))) if sc else 1.0
        else:
            r['score'] = round(max(abs(gz), abs(tz)), 3)
            r['p_value'] = min(1.0, 2.0 * min(_two_sided_p(gz), _two_sided_p(tz)))
    return {'reason': 'ok', 'windows': rows}


def fdr_label_windows(windows, fdr=None, z_secondary=None):
    """Add q_value and anomalous to pooled composition windows (in place) and return
    them. q_value is Benjamini-Hochberg over every window's p_value; a window is
    anomalous when q_value <= fdr. When z_secondary is given it is an ADDITIONAL
    requirement (the window's score must also reach that |z|), never a bypass of
    the FDR control: as an OR-gate a fixed |z| passed a constant fraction of
    windows by chance regardless of multiplicity. Defaults from STAT_PARAMS."""
    fdr = STAT_PARAMS['composition_fdr'] if fdr is None else fdr
    qvals = benjamini_hochberg([w['p_value'] for w in windows])
    for w, q in zip(windows, qvals):
        w['q_value'] = round(q, 4)
        # on the window's own max |z|, not its score: under --composition_score
        # dias the score is 0-3 points, and mapping the |z| threshold onto that
        # scale rounded it down (2.5 admitted |z| 2.1; below 1 disabled the gate)
        if 'gc_z' in w or 'tetra_z' in w:
            max_abs_z = max(abs(w.get('gc_z') or 0.0), abs(w.get('tetra_z') or 0.0))
        else:
            max_abs_z = w['score']
        w['anomalous'] = (q <= fdr) and (z_secondary is None or max_abs_z >= z_secondary)
    return windows

