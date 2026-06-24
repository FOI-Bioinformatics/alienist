### Ovlpranges
def computeOvlpRanges_wIdxs(hit_ranges,attribute=None):
    """
    inputs: array of ranges, input of form [start,identifier,end]
    outputs: array of ranges and the active hit_ranges index for that range
    UPDATE summer2019, now support with objects too
    """   
    events = {}
    for hit_range in hit_ranges:
        start = hit_range[0]
        end = hit_range[-1]
        query = hit_range[1]
        entry_id = hit_range[2]
        
        # Check if we have attribute we should parse from hit_range[1]
        if attribute != None: query = query.attribute
        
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
        ##/
        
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
        ##/
        
    return ranges
###/

### get overlap between two input ranges
def getRangeOvlp(range1,range2):
    num_bp_ovlp =-( ( max([range1[-1],range2[-1]]) - min(range1[0],range2[0]) ) - ( (range1[-1]-range1[0]) + (range2[-1]-range2[0]) ) )
    return num_bp_ovlp #Return: positive vals = numBPovlp. Neg vals: Distance ranges are apart
###/

### dict-init
def init(inp_dict,key,value):
    if not key in inp_dict:     inp_dict[key] = value
###/

### GC content
def gc_content(sequence):
    """Compute GC fraction of a nucleotide sequence. Ambiguous bases (N) are excluded."""
    seq = str(sequence).upper()
    gc = seq.count('G') + seq.count('C')
    total = len(seq) - seq.count('N')
    if total == 0:
        return 0.0
    return round(gc / total, 4)
###/

### Call insertions/deletions from a gapped pairwise alignment
def get_seq2_content_ranges_in_seq1_gaps(seq1,seq2,msa_base_coord=0,seq1_base_coord=0,seq2_base_coord=0):
    """Report ranges where gaps exist in seq1 and sequence exists in seq2.
    Call insertions into reference (seq1) of query (seq2).
    Call deletions by swapping: input query as seq1 and reference as seq2.
    Returns coordinates as (1) MSA-positions, (2) seq1/seq2 coordinates adjusted to base_coord.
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
        rangee_adjusted = [rangee[0]+msa_base_coord, rangee[1], rangee[-1]+msa_base_coord+2]
        if seq1_base_coord:
            rangee_adjusted[1]['seq1_start'] = rangee[1]['seq1_start']+seq1_base_coord
            rangee_adjusted[1]['seq1_end'] = rangee[1]['seq1_end']+seq1_base_coord
            if rangee_adjusted[1]['seq1_end'] != rangee_adjusted[1]['seq1_start']:      rangee_adjusted[1]['seq1_end'] += 2
        if seq2_base_coord:
            rangee_adjusted[1]['seq2_start'] = rangee[1]['seq2_start']+seq2_base_coord
            rangee_adjusted[1]['seq2_end'] = rangee[1]['seq2_end']+seq2_base_coord+2
        seq2_gap_content_ranges_coord_adjusted.append(rangee_adjusted)
    return seq2_gap_content_ranges_coord_adjusted
###/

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
###/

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
    Note: short sequences give noisy estimates; most informative for longer inserts."""
    f1 = _kmer_frequencies(seq1, k)
    f2 = _kmer_frequencies(seq2, k)
    if f1 is None or f2 is None:
        return None
    keys = set(f1) | set(f2)
    manhattan = sum(abs(f1.get(kmer, 0.0) - f2.get(kmer, 0.0)) for kmer in keys)
    return round(manhattan / 2.0, 4)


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


def taxonomic_distance(lineage_a, lineage_b):
    """Distance in [0, 1] between two root->leaf lineages based on shared depth.
    0 = identical lineage, ~1 = diverge at the root. Empty input -> 1.0."""
    if not lineage_a or not lineage_b:
        return 1.0
    shared = 0
    for a, b in zip(lineage_a, lineage_b):
        if a == b:
            shared += 1
        else:
            break
    return round(1.0 - shared / max(len(lineage_a), len(lineage_b)), 4)


def insertion_confidence(identity, coverage, gc_deviation, tetra_deviation, tax_distance):
    """Combine evidence into a foreign-insertion confidence score in [0, 1] and a
    label ('high'/'medium'/'low').

    Signals (each higher = more confidently a genuine, recent foreign insertion):
      - tax_distance:    taxonomic separation of host and inserted protein (0..1)
      - compositional:   GC and tetranucleotide deviation of the insert vs host
      - quality:         identification quality (identity to + coverage of the donor)

    gc_deviation may be signed (only magnitude matters) or None; tetra_deviation in
    [0,1] or None; if both compositional signals are unavailable a neutral 0.5 is used.
    Weights: 0.45 taxonomy, 0.30 compositional, 0.25 identification quality."""
    ident_norm = max(0.0, min(identity / 100.0, 1.0))
    cov_norm = max(0.0, min(coverage, 1.0))
    quality = (ident_norm + cov_norm) / 2.0

    components = []
    if gc_deviation is not None:
        components.append(min(abs(gc_deviation) / 0.15, 1.0))   # >=15% GC deviation saturates
    if tetra_deviation is not None:
        components.append(min(max(tetra_deviation, 0.0), 1.0))
    compositional = sum(components) / len(components) if components else 0.5

    score = 0.45 * tax_distance + 0.30 * compositional + 0.25 * quality
    score = round(max(0.0, min(score, 1.0)), 4)
    if score >= 0.66:
        label = 'high'
    elif score >= 0.40:
        label = 'medium'
    else:
        label = 'low'
    return score, label
###/


### Standalone sliding-window compositional anomaly scan
def composition_anomalies(sequence, window=5000, step=2500, z_threshold=2.5, min_windows=6):
    """Flag compositionally anomalous windows of a single contig.

    Independent of any protein alignment: slides a window along the contig and
    compares each window's nucleotide composition to the contig's own background.
    Two signals are used and each is z-scored across all windows of the contig:
      - GC fraction (gc_z)
      - tetranucleotide deviation vs the whole-contig profile (tetra_z)
    A window is flagged anomalous when either |z| reaches z_threshold; score is the
    larger of the two magnitudes. This complements the protein-family approach by
    catching horizontally transferred / non-coding islands that carry no usable
    protein hit.

    Coordinates are 1-based inclusive. The last window is anchored to the contig
    end so the tail is covered. Returns [] when the contig is shorter than one
    window or yields fewer than min_windows windows (too few to estimate a
    background). Each entry:
      {start, end, gc, gc_z, tetra_dev, tetra_z, score, anomalous}
    """
    seq = str(sequence).upper()
    L = len(seq)
    if L < window:
        return []

    # window start offsets (0-based), with the final window anchored to the end
    starts = list(range(0, L - window + 1, step))
    if starts[-1] != L - window:
        starts.append(L - window)
    if len(starts) < min_windows:
        return []

    whole_profile_ref = seq  # tetranucleotide deviation is measured against the whole contig
    rows = []
    for s in starts:
        sub = seq[s:s + window]
        gc = gc_content(sub)
        tetra = tetranucleotide_deviation(sub, whole_profile_ref)
        rows.append({'start': s + 1, 'end': s + window, 'gc': gc,
                     'tetra_dev': tetra if tetra is not None else 0.0})

    def _z(values):
        n = len(values)
        m = sum(values) / n
        var = sum((v - m) ** 2 for v in values) / n
        sd = var ** 0.5
        return [0.0 if sd == 0 else (v - m) / sd for v in values]

    gc_z = _z([r['gc'] for r in rows])
    tetra_z = _z([r['tetra_dev'] for r in rows])
    for r, gz, tz in zip(rows, gc_z, tetra_z):
        r['gc_z'] = round(gz, 3)
        r['tetra_z'] = round(tz, 3)
        r['score'] = round(max(abs(gz), abs(tz)), 3)
        r['anomalous'] = (abs(gz) >= z_threshold) or (abs(tz) >= z_threshold)
    return rows
###/

