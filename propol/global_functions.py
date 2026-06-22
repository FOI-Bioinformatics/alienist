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

