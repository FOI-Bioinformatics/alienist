"""Unit tests for the pure helper functions in propol.global_functions.

These cover the algorithmic core that the analysis pipeline relies on:
overlap-range computation, range overlap arithmetic, GC content, and the
insertion/deletion gap caller.
"""

from propol import global_functions as gf


# ---- gc_content -----------------------------------------------------------

def test_gc_content_pure_gc():
    assert gf.gc_content('GCGC') == 1.0


def test_gc_content_pure_at():
    assert gf.gc_content('ATAT') == 0.0


def test_gc_content_mixed():
    assert gf.gc_content('ATGC') == 0.5


def test_gc_content_excludes_n():
    # N bases are excluded from the denominator
    assert gf.gc_content('ATGCNN') == 0.5


def test_gc_content_all_n_is_zero():
    assert gf.gc_content('NNN') == 0.0


def test_gc_content_empty_is_zero():
    assert gf.gc_content('') == 0.0


def test_gc_content_case_insensitive():
    assert gf.gc_content('gcgc') == 1.0


# ---- getRangeOvlp ---------------------------------------------------------

def test_getrangeovlp_overlapping_is_positive():
    # [0,20] and [10,30] overlap by 10 bp
    assert gf.getRangeOvlp([0, 20], [10, 30]) == 10


def test_getrangeovlp_disjoint_is_negative():
    # [0,10] and [20,30] are 10 bp apart -> negative
    assert gf.getRangeOvlp([0, 10], [20, 30]) == -10


def test_getrangeovlp_touching_is_zero():
    assert gf.getRangeOvlp([0, 10], [10, 20]) == 0


# ---- computeOvlpRanges_wIdxs ---------------------------------------------

def test_ovlpranges_disjoint_yields_two_ranges():
    # input form: [start, identifier, end]
    ranges = gf.computeOvlpRanges_wIdxs([[0, 'q', 10], [20, 'q', 30]])
    assert len(ranges) == 2
    assert ranges[0][0] == 0 and ranges[0][2] == 10
    assert ranges[1][0] == 20 and ranges[1][2] == 30


def test_ovlpranges_overlapping_merges_into_one():
    ranges = gf.computeOvlpRanges_wIdxs([[0, 'q', 20], [10, 'q', 30]])
    assert len(ranges) == 1
    assert ranges[0][0] == 0 and ranges[0][2] == 30
    # The range records the entries active at the moment it opened. Because the
    # set of queries never changes (both are 'q'), no new sub-range is started,
    # so only the entry present at range-start is captured here.
    assert ranges[0][1]['q'] == {20}


# ---- get_seq2_content_ranges_in_seq1_gaps (INS/DEL caller) ----------------

def test_gap_caller_finds_single_insertion():
    # seq1 (reference) has a 2-column gap where seq2 (query) carries content
    seq1 = 'AB--CD'
    seq2 = 'ABXYCD'
    ranges = gf.get_seq2_content_ranges_in_seq1_gaps(seq1, seq2)
    assert len(ranges) == 1
    rangee = ranges[0]
    # gap spans MSA columns 2 and 3 -> positions 6..(9+2)
    assert rangee[0] == 6
    assert rangee[2] == 11
    # reference (seq1) does not advance across the gap; query (seq2) does
    assert rangee[1]['seq1_start'] == rangee[1]['seq1_end']
    assert rangee[1]['seq2_end'] > rangee[1]['seq2_start']


def test_gap_caller_no_gaps_returns_empty():
    assert gf.get_seq2_content_ranges_in_seq1_gaps('ABCD', 'WXYZ') == []


def test_gap_caller_two_separate_gaps():
    seq1 = 'A-B-C'
    seq2 = 'AXBYC'
    ranges = gf.get_seq2_content_ranges_in_seq1_gaps(seq1, seq2)
    assert len(ranges) == 2


# ---- extract_regions / remap_blast_coordinates (two-pass primitives) -------

def test_extract_regions_basic():
    sequences = {'ctg1': 'ABCDEFGHIJ'}
    records, origin = gf.extract_regions(sequences, [('ctg1', 3, 5)])
    assert records == [('region0', 'CDE')]          # 1-based inclusive 3..5
    assert origin['region0'] == {'contig': 'ctg1', 'offset': 2}


def test_extract_regions_padding_clamps_to_bounds():
    sequences = {'ctg1': 'ABCDEFGHIJ'}
    records, origin = gf.extract_regions(sequences, [('ctg1', 3, 5)], padding=100)
    # padding cannot run past the sequence ends
    assert records == [('region0', 'ABCDEFGHIJ')]
    assert origin['region0']['offset'] == 0


def test_extract_regions_skips_missing_contig():
    records, origin = gf.extract_regions({'ctg1': 'ACGT'}, [('ctgX', 1, 2)])
    assert records == []
    assert origin == {}


def test_remap_blast_coordinates_shifts_to_original_contig():
    sequences = {'ctg1': 'ABCDEFGHIJ'}
    _, origin = gf.extract_regions(sequences, [('ctg1', 3, 5)])
    # a hit at positions 1..3 of the extracted region maps back to 3..5 of ctg1
    row = ['region0', 'PROT', '99', '1', '0', '0', '1', '3', '1', '1', '1e-9', '50', '+', 'X', 'Y']
    out = gf.remap_blast_coordinates([row], origin)
    assert len(out) == 1
    assert out[0][0] == 'ctg1'
    assert out[0][6] == '3' and out[0][7] == '5'
    # non-coordinate fields are untouched
    assert out[0][1] == 'PROT' and out[0][13] == 'X'


def test_remap_drops_unknown_region_headers():
    out = gf.remap_blast_coordinates([['unknown', 'P', '9', '1', '0', '0', '1', '2']], {})
    assert out == []
