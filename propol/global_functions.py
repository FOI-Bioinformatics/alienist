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

