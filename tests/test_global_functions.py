"""Unit tests for the pure helper functions in alienist.global_functions.

These cover the algorithmic core that the analysis pipeline relies on:
overlap-range computation, range overlap arithmetic, GC content, and the
insertion/deletion gap caller.
"""

from alienist import global_functions as gf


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


# ---- open_maybe_gzip ------------------------------------------------------

def test_open_maybe_gzip_plain(tmp_path):
    p = tmp_path / 'x.txt'
    p.write_text('hello\nworld\n')
    with gf.open_maybe_gzip(str(p)) as fo:
        assert fo.read() == 'hello\nworld\n'


def test_open_maybe_gzip_gzipped(tmp_path):
    import gzip
    p = tmp_path / 'x.txt.gz'
    with gzip.open(str(p), 'wt') as fo:
        fo.write('compressed\n')
    with gf.open_maybe_gzip(str(p)) as fo:
        assert fo.read() == 'compressed\n'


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


def test_gap_caller_content_coords_no_upstream_gap():
    # insertion frame: seq1=reference, seq2=query, 3 nt per column.
    # X,Y are the insert -> query nt 7..12 with a 1-based query base of 1.
    seq1 = 'AB--CD'
    seq2 = 'ABXYCD'
    ranges = gf.get_seq2_content_ranges_in_seq1_gaps(
        seq1, seq2, seq2_base_coord=1, seq2_step=3)
    d = ranges[0][1]
    assert d['content_start'] == 7 and d['content_end'] == 12


def test_gap_caller_content_coords_drift_free_with_upstream_query_gap():
    # A query gap (deletion vs the reference) BEFORE the insertion must NOT shift the
    # reported insert query coordinates. Columns: A/A, B/-, C/C, -/X, -/Y, D/D.
    # Query nt: A=1-3, (B is a query gap), C=4-6, X=7-9, Y=10-12, D=13-15.
    # So the insert (X,Y) is query nt 7..12 -- the MSA-column frame would drift to 10..15.
    seq1 = 'ABC--D'   # reference
    seq2 = 'A-CXYD'   # query (gap at column 1)
    ranges = gf.get_seq2_content_ranges_in_seq1_gaps(
        seq1, seq2, seq2_base_coord=1, seq2_step=3)
    d = ranges[0][1]
    assert d['content_start'] == 7 and d['content_end'] == 12


def test_gap_caller_content_coords_deletion_amino_acid_units():
    # deletion frame: seq1=query, seq2=reference, 1 AA per column.
    # X,Y (reference residues 3,4) are deleted from the query.
    seq1 = 'AB--E'   # query (gap where reference has content)
    seq2 = 'ABXYE'   # reference
    ranges = gf.get_seq2_content_ranges_in_seq1_gaps(
        seq1, seq2, seq2_base_coord=1, seq2_step=1)
    d = ranges[0][1]
    assert d['content_start'] == 3 and d['content_end'] == 4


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


# ---- tetranucleotide_deviation --------------------------------------------

def test_tetra_identical_is_zero():
    seq = 'ACGTACGTACGTACGTACGTACGT'
    assert gf.tetranucleotide_deviation(seq, seq) == 0.0


def test_tetra_different_composition_is_high():
    a = 'AAAAAAAAAAAAAAAAAAAA'
    b = 'GCGCGCGCGCGCGCGCGCGC'
    dev = gf.tetranucleotide_deviation(a, b)
    assert dev is not None and dev > 0.9


def test_tetra_too_short_returns_none():
    assert gf.tetranucleotide_deviation('AC', 'ACGTACGT') is None


def test_tetra_ignores_non_acgt():
    # a sequence of only N has no valid 4-mers
    assert gf.tetranucleotide_deviation('NNNNNNNN', 'ACGTACGT') is None


# ---- lca_of_lineages ------------------------------------------------------

def test_lca_common_prefix():
    a = ['Bacteria', 'Proteobacteria', 'Gamma', 'Enterobacteriaceae', 'Escherichia']
    b = ['Bacteria', 'Proteobacteria', 'Gamma', 'Enterobacteriaceae', 'Salmonella']
    assert gf.lca_of_lineages([a, b]) == ['Bacteria', 'Proteobacteria', 'Gamma', 'Enterobacteriaceae']


def test_lca_disjoint_is_empty():
    assert gf.lca_of_lineages([['Bacteria', 'X'], ['Archaea', 'Y']]) == []


def test_lca_single_lineage_is_itself():
    assert gf.lca_of_lineages([['A', 'B', 'C']]) == ['A', 'B', 'C']


# ---- taxonomic_distance ---------------------------------------------------

def test_taxdistance_identical_is_zero():
    lin = ['Bacteria', 'Proteobacteria', 'Escherichia']
    assert gf.taxonomic_distance(lin, lin) == 0.0


def test_taxdistance_early_divergence_is_high():
    a = ['Bacteria', 'Proteobacteria', 'Gamma', 'Entero', 'Escherichia']
    b = ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales', 'Bacillus']
    d = gf.taxonomic_distance(a, b)
    assert d > 0.7


def test_taxdistance_empty_is_no_evidence():
    # an empty lineage is unknown, not "far apart": None drops the signal
    assert gf.taxonomic_distance([], ['A']) is None
    assert gf.taxonomic_distance(['A'], []) is None


def test_taxdistance_ancestor_is_no_evidence():
    # a UniRef50 cluster resolved only to the phylum is not a distant donor:
    # it may be the host's own lineage, unresolved. The old depth formula gave 0.67.
    host = ['Bacteria', 'Pseudomonadota', 'Gammaproteobacteria', 'Enterobacterales',
            'Enterobacteriaceae', 'Escherichia']
    assert gf.taxonomic_distance(host, host[:2]) is None
    assert gf.taxonomic_distance(host[:2], host) is None
    # a lineage that truly diverges at the phylum still scores high
    assert gf.taxonomic_distance(host, ['Bacteria', 'Bacillota']) > 0.7


# ---- insertion_confidence -------------------------------------------------

def test_confidence_foreign_high():
    # cross-superkingdom, strong GC + tetra deviation, high identity & coverage
    score, label, n, ev = gf.insertion_confidence(identity=95, coverage=1.0,
                                                  gc_deviation=0.25, tetra_zscore=4.0,
                                                  tax_distance=0.9)
    assert label == 'high' and score >= 0.66
    assert n == 3 and ev == 'taxonomy,composition,quality'


def test_confidence_native_low():
    # same family, negligible composition deviation, modest identity
    score, label, _, _ = gf.insertion_confidence(identity=60, coverage=0.5,
                                                 gc_deviation=0.01, tetra_zscore=0.2,
                                                 tax_distance=0.1)
    assert label == 'low' and score < 0.40


def test_confidence_ranks_foreign_above_native():
    foreign = gf.insertion_confidence(95, 1.0, 0.25, 4.0, 0.9)[0]
    native = gf.insertion_confidence(95, 1.0, 0.01, 0.2, 0.1)[0]
    assert foreign > native


def test_confidence_missing_composition_renormalises():
    # missing GC and tetra -> compositional component dropped, weights renormalised
    # over taxonomy + quality only; no silent favourable 0.5 imputation.
    score, label, n, ev = gf.insertion_confidence(90, 1.0, None, None, 0.8)
    assert 0.0 <= score <= 1.0
    assert n == 2 and 'composition' not in ev


def test_confidence_only_identity_signal():
    score, label, n, ev = gf.insertion_confidence(95, None, None, None, None)
    assert n == 1 and ev == 'quality'


def test_robust_z_leave_one_out_outlier():
    # a strong outlier should score high without deflating its own z (leave-one-out)
    vals = [0.3, 0.31, 0.29, 0.30, 0.32, 0.28, 0.9]
    zs = gf._robust_z(vals)
    assert abs(zs[-1]) > 5
    assert all(abs(z) < 3 for z in zs[:-1])


def test_benjamini_hochberg_monotone_and_bounds():
    q = gf.benjamini_hochberg([0.001, 0.2, 0.5, 0.04, 0.9])
    assert all(0.0 <= v <= 1.0 for v in q)
    assert q[0] <= q[3] <= q[1]  # smaller p -> smaller-or-equal q


def test_tetra_zscore_length_gate():
    assert gf.tetranucleotide_zscore('ACGT' * 10, 'ACGT' * 5000) is None


# ---- mobility_evidence -----------------------------------------------------

def test_mobility_evidence_categories():
    assert gf.mobility_evidence('Integrase core domain protein') == 'integrase'
    assert gf.mobility_evidence('IS3 family transposase') == 'transposase'
    assert gf.mobility_evidence('Site-specific recombinase') == 'recombinase'
    assert gf.mobility_evidence('Phage major capsid protein') == 'phage'
    assert gf.mobility_evidence('Conjugal transfer relaxase TraI') == 'conjugation'


def test_mobility_evidence_none_for_housekeeping():
    assert gf.mobility_evidence('RecName: Full=Beta-lactamase') == ''
    assert gf.mobility_evidence('') == ''
    assert gf.mobility_evidence(None) == ''


# ---- flanking_direct_repeat (target-site duplication) ----------------------

def test_tsd_detected_when_flanks_duplicated():
    # element 'XXXXXX' flanked by the direct repeat 'ACGTA' (a 5 bp TSD)
    tsd = 'ACGTA'
    seq = 'TTTT' + tsd + 'GGGGGGGG' + tsd + 'CCCC'
    ins_start = len('TTTT') + len(tsd) + 1          # 1-based start of the element
    ins_end = ins_start + len('GGGGGGGG') - 1
    assert gf.flanking_direct_repeat(seq, ins_start, ins_end) == 5


def test_tsd_absent_returns_zero():
    seq = 'TTTTACGTAGGGGGGGGTCAGTCCCC'   # flanks differ
    assert gf.flanking_direct_repeat(seq, 10, 17) == 0


def test_tsd_rejects_homopolymer_flanks():
    # 'AAAA' on both sides is low-complexity, not a real TSD
    seq = 'CGCG' + 'AAAA' + 'GGGGGGGG' + 'AAAA' + 'CGCG'
    ins_start = 4 + 4 + 1
    ins_end = ins_start + 8 - 1
    assert gf.flanking_direct_repeat(seq, ins_start, ins_end) == 0


def test_tsd_out_of_bounds_is_safe():
    assert gf.flanking_direct_repeat('ACGT', 1, 4) == 0
    assert gf.flanking_direct_repeat('', 1, 1) == 0


def test_tsd_supported_gates_on_the_calibratable_minimum_length():
    # the .ins.tsv value is '' (no --query) or an int
    assert gf.tsd_supported('') is False
    assert gf.tsd_supported(0) is False
    assert gf.tsd_supported(gf.STAT_PARAMS['tsd_min_length'] - 1) is False
    assert gf.tsd_supported(gf.STAT_PARAMS['tsd_min_length']) is True
    assert gf.tsd_supported(3, params={'tsd_min_length': 3}) is True
    assert gf.tsd_supported('12') is True


def test_tsd_rejects_periodic_background():
    # a perfectly periodic region (tandem 'ACGT') must not be read as a TSD: the
    # flanks match only because the whole region repeats, not because of a duplication
    seq = 'ACGT' * 100
    # element spans the middle; flanks are part of the same periodic run
    assert gf.flanking_direct_repeat(seq, 121, 240) == 0


def test_tsd_still_detected_next_to_distinct_element():
    tsd = 'ACGTA'
    seq = 'TTTT' + tsd + 'GGCCGGCCAT' + tsd + 'CCCC'   # element differs from the TSD
    ins_start = len('TTTT') + len(tsd) + 1
    ins_end = ins_start + len('GGCCGGCCAT') - 1
    assert gf.flanking_direct_repeat(seq, ins_start, ins_end) == 5


# ---- codon usage bias ------------------------------------------------------

def test_revcomp():
    assert gf.revcomp('ACGT') == 'ACGT'
    assert gf.revcomp('AAAC') == 'GTTT'


def test_codon_counts_skips_stops_and_n():
    # ATG(M) AAA(K) TAA(stop) NNN -> only ATG and AAA counted
    c = gf.codon_counts('ATGAAATAANNN')
    assert c == {'ATG': 1, 'AAA': 1}


def test_codon_usage_distance_identical_is_zero():
    ref = gf.codon_counts('CTGCTGCTGCTG' * 30)   # all Leu -> CTG
    ins = gf.codon_counts('CTGCTGCTGCTG' * 10)
    assert gf.codon_usage_distance(ins, ref, min_codons=10) == 0.0


def test_codon_usage_distance_opposite_synonymous_is_high():
    # reference uses CTG for Leu; insert uses TTA for Leu (same amino acid, different codon)
    ref = gf.codon_counts('CTG' * 200)
    ins = gf.codon_counts('TTA' * 100)
    d = gf.codon_usage_distance(ins, ref, min_codons=10)
    assert d is not None and d > 0.9


def test_codon_usage_distance_too_short_is_none():
    ref = gf.codon_counts('CTG' * 200)
    assert gf.codon_usage_distance(gf.codon_counts('CTG'), ref, min_codons=60) is None


# ---- overlap-aware tile de-duplication -------------------------------------

def _blast6(qseqid, sseqid, qstart, qend, bitscore):
    return [qseqid, sseqid, '90.0', '100', '5', '1', str(qstart), str(qend),
            '1', '100', '1e-50', str(bitscore), '+', 'M' * 10, 'M' * 10]


def test_dedupe_tiled_hits_collapses_overlap_zone_duplicates():
    # same gene seen from two adjacent tiles: boundaries differ slightly, exact
    # comparison would keep both; overlap-aware dedup keeps the higher bitscore
    rows = [_blast6('c1', 'P1', 1000, 2000, 180.0),
            _blast6('c1', 'P1', 1010, 2005, 200.0)]
    out = gf.dedupe_tiled_hits(rows)
    assert len(out) == 1
    assert out[0][11] == '200.0'


def test_dedupe_tiled_hits_keeps_distinct_hits():
    rows = [_blast6('c1', 'P1', 1000, 2000, 180.0),
            _blast6('c1', 'P1', 5000, 6000, 170.0),    # same subject, elsewhere
            _blast6('c1', 'P2', 1000, 2000, 160.0),    # other subject, same spot
            _blast6('c2', 'P1', 1000, 2000, 150.0)]    # other contig
    assert len(gf.dedupe_tiled_hits(rows)) == 4


def test_dedupe_tiled_hits_exact_duplicates_and_minus_strand():
    rows = [_blast6('c1', 'P1', 2000, 1000, 180.0),    # minus strand (qstart>qend)
            _blast6('c1', 'P1', 2000, 1000, 180.0)]
    assert len(gf.dedupe_tiled_hits(rows)) == 1


def test_dedupe_tiled_hits_small_overlap_not_collapsed():
    # 20% overlap of the shorter span: two neighbouring genes, not a duplicate
    rows = [_blast6('c1', 'P1', 1000, 2000, 180.0),
            _blast6('c1', 'P1', 1800, 2900, 170.0)]
    assert len(gf.dedupe_tiled_hits(rows)) == 2


# ---- drift-free query-position walk ----------------------------------------

def test_iter_query_positions_no_gaps():
    # plain alignment: positions step by 3 per column
    walked = list(gf.iter_query_positions('MMMM', 'MMMM', qstart=10, step=3))
    assert [p for p, _r, _q in walked] == [10, 13, 16, 19]


def test_iter_query_positions_query_gap_does_not_drift():
    # a 2-column query gap: reference residues the query lacks. The positions
    # after the gap must continue from the last query base, not jump by 6.
    qseq = 'MM--MM'
    rseq = 'MMDDMM'
    walked = list(gf.iter_query_positions(qseq, rseq, qstart=1, step=3))
    positions = [p for p, _r, q in walked if q != '-']
    assert positions == [1, 4, 7, 10]
    # the naive arithmetic qstart + column*3 would report 13 and 16 for the
    # last two columns instead of 7 and 10


def test_iter_query_positions_reference_gap_advances_query():
    # reference gap (an insertion in the query): query positions keep advancing
    qseq = 'MMII'
    rseq = 'MM--'
    positions = [p for p, _r, _q in gf.iter_query_positions(qseq, rseq, qstart=1, step=3)]
    assert positions == [1, 4, 7, 10]


# ---- FDR gate: the secondary |z| must never bypass the correction ----------

def _mk_windows(pairs):
    return [{'p_value': p, 'score': z} for p, z in pairs]


def test_fdr_gate_not_bypassed_by_raw_z():
    # a high-|z| window whose q-value fails the FDR must NOT be anomalous when
    # the secondary gate is off (the default)
    wins = _mk_windows([(0.4, 3.0)] + [(0.5, 0.5)] * 50)
    out = gf.fdr_label_windows(wins, fdr=0.05, z_secondary=None)
    assert not any(w['anomalous'] for w in out)


def test_z_secondary_is_an_additional_requirement():
    # when set, an FDR-passing window must ALSO reach the |z| to be flagged
    wins = _mk_windows([(1e-9, 1.0), (1e-9, 5.0)] + [(0.9, 0.2)] * 20)
    out = gf.fdr_label_windows(wins, fdr=0.05, z_secondary=2.5)
    flagged = [w for w in out if w['anomalous']]
    assert len(flagged) == 1 and flagged[0]['score'] == 5.0


# ---- insertion confidence: missing coverage is dropped, not imputed --------

def test_insertion_confidence_missing_coverage_is_dropped_not_imputed():
    # Using coverage=1.0 as the reference cannot distinguish "dropped from the
    # sub-average" from "imputed as 1.0"; both give the same number. Compare
    # against a coverage that is neither 0 nor 1 so only the drop behaviour fits.
    ident = 80.0
    no_cov, _, n_no, ev_no = gf.insertion_confidence(ident, None, None, None, None)
    cov_half, _, _, _ = gf.insertion_confidence(ident, 0.5, None, None, None)
    cov_zero, _, _, _ = gf.insertion_confidence(ident, 0.0, None, None, None)
    cov_full, _, _, _ = gf.insertion_confidence(ident, 1.0, None, None, None)

    # dropped -> the quality component is the identity alone (0.8)
    assert no_cov == round(0.8, 4)
    # not imputed as 0, not imputed as 0.5, not imputed as 1
    assert no_cov > cov_zero
    assert no_cov > cov_half
    assert no_cov < cov_full
    # and the signal accounting is unchanged by the missing input
    assert n_no == 1 and ev_no == 'quality'


# ---- calibration overlay ----------------------------------------------------

def test_calibration_overlay_and_bool_rejection(tmp_path, monkeypatch):
    import json
    overlay = tmp_path / 'calibration.json'
    overlay.write_text(json.dumps({'region_high': 0.77, 'confidence_high': True}))
    monkeypatch.setenv('ALIENIST_CALIBRATION', str(overlay))
    values = gf._load_calibration()
    assert values['region_high'] == 0.77                      # overlay wins
    assert values['confidence_high'] != 1                     # bool rejected
    assert values['confidence_high'] == gf._STAT_DEFAULTS['confidence_high'] or \
        values['confidence_high'] == gf.STAT_PARAMS['confidence_high']


# ---- tiled dedup must not delete real loci ---------------------------------
#
# Regression: clusters used to adopt the winning row's span as their comparison
# key, so a chain of overlapping HSPs walked along the contig and collapsed into
# a single row. All four earlier tests used two-hit inputs, which cannot express
# a chain, so they passed while real alignments were being dropped.

def test_dedupe_chained_hsps_are_not_collapsed_into_one():
    # three HSPs of one subject, each overlapping its neighbour: the outer two
    # share only 1 bp and are distinct loci, so they must not merge
    rows = [_blast6('c1', 'P1', 1000, 2000, 180.0),
            _blast6('c1', 'P1', 1500, 2500, 190.0),
            _blast6('c1', 'P1', 2000, 3000, 200.0)]
    out = gf.dedupe_tiled_hits(rows)
    assert len(out) == 2, 'a chain of overlapping HSPs must not collapse to one locus'


def test_dedupe_is_independent_of_input_order():
    import random
    rows = [_blast6('c1', 'P1', 1000, 2000, 180.0),
            _blast6('c1', 'P1', 1500, 2500, 190.0),
            _blast6('c1', 'P1', 2000, 3000, 200.0)]
    expected = sorted(tuple(r) for r in gf.dedupe_tiled_hits(rows))
    for seed in range(8):
        shuffled = rows[:]
        random.Random(seed).shuffle(shuffled)
        assert sorted(tuple(r) for r in gf.dedupe_tiled_hits(shuffled)) == expected


def test_dedupe_keeps_a_tandem_array():
    # four separate copies of one gene across tiles: all are real loci
    rows = [_blast6('c1', 'P1', 1000, 1500, 180.0),
            _blast6('c1', 'P1', 2000, 2500, 170.0),
            _blast6('c1', 'P1', 3000, 3500, 160.0),
            _blast6('c1', 'P1', 4000, 4500, 150.0)]
    assert len(gf.dedupe_tiled_hits(rows)) == 4


def test_dedupe_still_collapses_a_genuine_tile_duplicate():
    # the case the function exists for: one gene seen from two tiles, boundaries
    # differing by a few residues -> one row, the better alignment kept
    rows = [_blast6('c1', 'P1', 1000, 2000, 180.0),
            _blast6('c1', 'P1', 1010, 2005, 200.0)]
    out = gf.dedupe_tiled_hits(rows)
    assert len(out) == 1 and out[0][11] == '200.0'


# ---- inclusive union of assigned ranges ------------------------------------
#
# computeOvlpRanges_wIdxs emits boundary-to-boundary segments that SHARE their
# endpoints, so summing each segment's inclusive length counts every join twice
# and can report more assigned sequence than the contig contains.

def test_union_bp_merges_segments_that_share_an_endpoint():
    # the shape the winner-range machinery actually produces: 0..30 is 31 bp
    assert gf.union_bp([(0, 10), (10, 20), (20, 30)]) == 31


def test_union_bp_single_and_empty():
    assert gf.union_bp([(100, 200)]) == 101
    assert gf.union_bp([]) == 0


def test_union_bp_disjoint_and_nested_and_unsorted():
    assert gf.union_bp([(0, 10), (110, 120)]) == 11 + 11
    assert gf.union_bp([(100, 200), (120, 150)]) == 101      # nested
    assert gf.union_bp([(20, 30), (0, 10)]) == 22            # unsorted input
    assert gf.union_bp([(0, 10), (0, 10)]) == 11             # exact duplicates


def test_union_bp_accepts_reversed_bounds():
    assert gf.union_bp([(30, 20)]) == 11


def test_union_bp_never_exceeds_the_covered_extent():
    ranges = [(1, 500), (400, 900), (890, 1000)]
    assert gf.union_bp(ranges) == 1000


# ---- merged interval index -------------------------------------------------

def test_merge_intervals_merges_overlapping_and_adjacent():
    assert gf.merge_intervals([(1, 10), (5, 20)]) == [(1, 20)]
    assert gf.merge_intervals([(1, 10), (11, 20)]) == [(1, 20)]      # adjacent
    assert gf.merge_intervals([(1, 10), (100, 200)]) == [(1, 10), (100, 200)]
    assert gf.merge_intervals([]) == []
    assert gf.merge_intervals([(20, 10)]) == [(10, 20)]              # reversed bounds


def test_overlaps_any_matches_a_linear_scan():
    raw = [(100, 200), (500, 600), (1000, 1100)]
    merged = gf.merge_intervals(raw)
    for probe in [(150, 160), (99, 100), (200, 201), (201, 499), (0, 5000), (700, 800)]:
        linear = any(not (probe[1] < s or probe[0] > e) for s, e in raw)
        assert gf.overlaps_any(merged, *probe) == linear, probe


def test_overlaps_any_on_an_empty_set():
    assert gf.overlaps_any([], 1, 100) is False


# ---- statistics guards (audit 2026-10-12, step 2) --------------------------

def test_insertion_confidence_zero_weights_do_not_divide_by_zero(monkeypatch):
    # a calibration that zeroes every present weight used to raise
    # ZeroDivisionError at the wsum division
    params = dict(gf.STAT_PARAMS)
    params.update({'confidence_weight_taxonomy': 0.0, 'confidence_weight_quality': 0.0})
    monkeypatch.setattr(gf, 'STAT_PARAMS', params)
    assert gf.insertion_confidence(95.0, 0.9, None, None, 1.0) == (0.0, 'low', 0, '')


def test_insertion_confidence_non_positive_saturate_drops_the_signal(monkeypatch):
    params = dict(gf.STAT_PARAMS)
    params.update({'gc_deviation_saturate': 0.0, 'tetra_z_saturate': 0.0})
    monkeypatch.setattr(gf, 'STAT_PARAMS', params)
    score, _label, n, evidence = gf.insertion_confidence(95.0, 0.9, 0.12, 4.0, 1.0)
    assert 'composition' not in evidence and n == 2 and 0 <= score <= 1


def test_insertion_confidence_all_none_is_low_with_no_evidence():
    assert gf.insertion_confidence(None, None, None, None, None) == (0.0, 'low', 0, '')


def test_unambiguous_length_counts_non_n_bases():
    assert gf.unambiguous_length('ACGTNNnn') == 4
    assert gf.unambiguous_length('NNNN') == 0
    assert gf.unambiguous_length('') == 0


def test_robust_location_scale_falls_back_to_sd_when_mad_is_zero():
    # more than half identical -> MAD 0; the SD fallback still yields a scale
    loc, scale = gf._robust_location_scale([1.0, 1.0, 1.0, 1.0, 1.0, 5.0])
    assert scale > 0 and loc != 1.0
    loc, scale = gf._robust_location_scale([2.0, 2.0, 2.0])
    assert scale == 0 and loc == 2.0


def test_tetra_zscore_scores_an_atypical_insert_on_a_mostly_uniform_host():
    # Host: twelve identical 1 kb chunks plus one odd chunk, so the MAD of the
    # chunk-to-host distances is exactly zero. The previous implementation then
    # returned 0.0 for ANY insert; with the SD fallback an insert of very different
    # tetranucleotide structure is scored as an outlier.
    import random
    def dna(seed, n):
        return ''.join(random.Random(seed).choices('ACGT', k=n))
    chunk = dna(11, 1000)
    host = chunk * 12 + dna(12, 1000)
    structured = 'ACGTTGCA' * 125
    z = gf.tetranucleotide_zscore(structured, host)
    assert z is not None and z > 3.0, z
    # the dominant chunk itself stays typical (below the saturate threshold)
    assert abs(gf.tetranucleotide_zscore(chunk, host)) < 3.0


def test_validate_calibration_accepts_the_shipped_parameters():
    assert gf.validate_calibration(gf.STAT_PARAMS) == []
    assert gf.validate_calibration(gf._STAT_DEFAULTS) == []


def test_validate_calibration_reports_each_class_of_problem():
    bad = dict(gf._STAT_DEFAULTS)
    bad.update({'confidence_weight_taxonomy': 0.0, 'confidence_weight_composition': 0.0,
                'confidence_weight_quality': 0.0, 'gc_deviation_saturate': 0.0,
                'confidence_medium': 0.9, 'confidence_high': 0.5, 'composition_fdr': 1.5,
                'region_tsd_bonus': -0.1, 'tsd_min_length': 1})
    keys = {k for k, _m in gf.validate_calibration(bad)}
    assert {'confidence_weight_taxonomy', 'gc_deviation_saturate', 'confidence_medium',
            'composition_fdr', 'region_tsd_bonus', 'tsd_min_length'} <= keys


def _load_with_overlay(tmp_path, monkeypatch, text):
    overlay = tmp_path / 'calibration.json'
    overlay.write_text(text)
    monkeypatch.setenv('ALIENIST_CALIBRATION', str(overlay))
    return gf._load_calibration()


def test_calibration_loader_ignores_a_non_object_file_with_a_warning(tmp_path, monkeypatch, capsys):
    # a top-level list used to raise AttributeError on .items() at import time
    values = _load_with_overlay(tmp_path, monkeypatch, '[1, 2, 3]')
    assert values['confidence_high'] == gf.STAT_PARAMS['confidence_high']
    assert 'not a JSON object' in capsys.readouterr().err


def test_calibration_loader_warns_on_unknown_keys(tmp_path, monkeypatch, capsys):
    values = _load_with_overlay(tmp_path, monkeypatch, '{"confidense_high": 0.9}')
    assert 'confidense_high' not in values
    assert "unknown parameter 'confidense_high'" in capsys.readouterr().err


def test_calibration_loader_rejects_non_finite_numbers(tmp_path, monkeypatch, capsys):
    values = _load_with_overlay(tmp_path, monkeypatch, '{"region_high": NaN, "region_medium": -Infinity}')
    assert values['region_high'] == gf.STAT_PARAMS['region_high']
    assert values['region_medium'] == gf.STAT_PARAMS['region_medium']
    assert 'not a finite number' in capsys.readouterr().err


def test_calibration_loader_resets_an_inconsistent_threshold_pair(tmp_path, monkeypatch, capsys):
    # medium above high: the offending key is reset to its default, with a warning
    values = _load_with_overlay(tmp_path, monkeypatch, '{"confidence_medium": 0.95}')
    assert values['confidence_medium'] == gf._STAT_DEFAULTS['confidence_medium']
    assert 'reset to default' in capsys.readouterr().err


def test_calibration_loader_resets_zero_weights(tmp_path, monkeypatch, capsys):
    text = ('{"confidence_weight_taxonomy": 0, "confidence_weight_composition": 0, '
            '"confidence_weight_quality": 0}')
    values = _load_with_overlay(tmp_path, monkeypatch, text)
    assert values['confidence_weight_taxonomy'] == gf._STAT_DEFAULTS['confidence_weight_taxonomy']
    assert 'sum to 0' in capsys.readouterr().err
# ---- atomic_write -----------------------------------------------------------

def test_atomic_write_moves_the_file_into_place_on_success(tmp_path):
    target = tmp_path / 'out.tsv'
    with gf.atomic_write(str(target)) as fo:
        fo.write('a\tb\n')
        assert not target.exists(), 'target must not appear before the write completes'
    assert target.read_text() == 'a\tb\n'
    assert [p.name for p in tmp_path.iterdir()] == ['out.tsv'], 'no temporary file left behind'


def test_atomic_write_leaves_no_partial_file_on_error(tmp_path):
    target = tmp_path / 'out.tsv'
    target.write_text('previous complete output\n')
    with __import__('pytest').raises(RuntimeError):
        with gf.atomic_write(str(target)) as fo:
            fo.write('half a row')
            raise RuntimeError('simulated crash mid-write')
    assert target.read_text() == 'previous complete output\n', 'the old file is untouched'
    assert [p.name for p in tmp_path.iterdir()] == ['out.tsv'], 'the temporary file is removed'


def test_robust_z_is_exactly_zero_on_identical_values_despite_rounding():
    # found by the property test: the SD fallback amplified last-bit rounding of
    # the mean into a ~1e-10 scale and z-scores of order 1 on constant input
    values = [699051.5120506168] * 4
    assert gf._robust_z(values) == [0.0] * 4
    assert gf._robust_location_scale(values)[1] == 0.0
    assert gf.tetranucleotide_zscore('ACGT' * 300, ('ACGT' * 300) * 12) == 0.0


def test_robust_location_scale_keeps_the_exact_location_on_identical_values():
    # found by the property test: sum/n of three copies of a value can differ
    # from it by one ulp, and the location reported for a spread-free input must
    # be the value itself, not the rounded mean
    values = [3.5857188775628212e-239] * 3
    assert gf._robust_location_scale(values) == (values[0], 0.0)


def test_robust_z_is_finite_on_a_subnormal_spread_and_a_huge_deviation():
    import math
    # both found by the property test after 1.8.0: the leave-one-out scale of
    # [0.0, 2.2e-311] is about 1e-311, so the z of 1.0 overflowed to inf; and a
    # 1e308 deviation over any small real scale overflows the division
    zs = gf._robust_z([0.0, 1.0, 2.225073858507e-311])
    assert all(math.isfinite(z) for z in zs), zs
    assert zs[1] == 0.0, 'a numerically-zero spread scores the outlier 0, not inf'
    zs = gf._robust_z([0.0, 1e-8, 2e-8, 1e308])
    assert all(math.isfinite(z) for z in zs) and zs[-1] > 1e300
    assert 0.0 <= gf._two_sided_p(zs[-1]) <= 1e-300


# ---- audit 2026-10-28, A4 / P1 ----------------------------------------------

def _slow_robust_z(values):
    """The pre-P1 O(n^2) estimator, kept as the reference the fast one must equal."""
    import math
    n = len(values)
    if n < 2:
        return [0.0] * n
    zs = []
    for i in range(n):
        rest = values[:i] + values[i + 1:]
        med, scale = gf._robust_location_scale(rest)
        if scale == 0:
            zs.append(0.0)
            continue
        z = (values[i] - med) / scale
        if math.isinf(z):
            z = math.copysign(1e308, z)
        zs.append(z)
    return zs


def test_robust_z_fast_path_equals_the_leave_one_out_definition():
    import random
    rng = random.Random(7)
    for n in (2, 3, 4, 5, 8, 9, 50, 301):
        for _ in range(20):
            kind = rng.random()
            if kind < 0.3:
                vals = [rng.choice([0.4, 0.41, 0.5]) for _ in range(n)]   # many ties, MAD often 0
            elif kind < 0.45:
                vals = [0.4] * n
            else:
                vals = [rng.gauss(0.4, 0.02) for _ in range(n)]
            assert gf._robust_z(vals) == _slow_robust_z(vals), (n, vals[:5])


def test_robust_z_scales_to_a_large_genome():
    """40,000 windows (a 100 Mb assembly at the default step) took ~10 min per
    signal with the per-element recomputation; it must be seconds, not minutes."""
    import random, time
    rng = random.Random(1)
    vals = [rng.gauss(0.4, 0.02) for _ in range(40000)]
    t0 = time.time()
    gf._robust_z(vals)
    assert time.time() - t0 < 10.0


def test_insert_is_left_out_of_its_own_host_background():
    """A4: with the insert inside the host sequence it shaped its own null and
    the tetranucleotide z was deflated; parse now passes the contig with the
    insert span excised. This pins the magnitude of that effect at the function
    level on a planted island."""
    import random
    rng = random.Random(11)

    def dna(n, gc):
        return ''.join((rng.choice('GC') if rng.random() < gc else rng.choice('AT')) for _ in range(n))

    host = dna(200000, 0.35)
    ins = dna(5000, 0.60)
    contig = host[:100000] + ins + host[100000:]
    z_with = gf.tetranucleotide_zscore(ins, contig)
    z_without = gf.tetranucleotide_zscore(ins, host)
    assert z_without > z_with
    assert gf.gc_content(host) < gf.gc_content(contig) < gf.gc_content(ins)


# ---- audit 2026-10-28, B8 / B12 / P2 ----------------------------------------

def test_overlaps_any_with_precomputed_ends_matches_the_plain_call():
    merged = gf.merge_intervals([(10, 20), (30, 40), (100, 200)])
    ends = gf.interval_ends(merged)
    for s, e in ((1, 5), (5, 10), (21, 29), (35, 36), (150, 300), (201, 202)):
        assert gf.overlaps_any(merged, s, e, ends) == gf.overlaps_any(merged, s, e)


def test_gap_content_ranges_base_zero_is_the_base_one_frame_shifted():
    """B12: a base coordinate of 0 used to skip the +2 end adjustment, so base-0
    output disagreed with base-1 output by more than the shift."""
    r0 = gf.get_seq2_content_ranges_in_seq1_gaps('AB--CD', 'ABXYCD', 0, 0, 0, 3)[0][1]
    r1 = gf.get_seq2_content_ranges_in_seq1_gaps('AB--CD', 'ABXYCD', 1, 1, 1, 3)[0][1]
    for key in ('seq1_start', 'seq1_end', 'seq2_start', 'seq2_end', 'content_start', 'content_end'):
        assert r1[key] - r0[key] == 1, key


def test_z_secondary_uses_the_window_max_abs_z_under_dias_scoring():
    """Audit 2026-11-01 L4: under --composition_score dias the score is 0-3
    points; the |z| threshold was mapped onto it by rounding down, so 2.5
    admitted a window with max |z| 2.1 and any value below 1 disabled the gate."""
    wins = [{'p_value': 1e-12, 'score': 2.0, 'gc_z': 2.1, 'tetra_z': 0.4},
            {'p_value': 1e-12, 'score': 3.0, 'gc_z': -0.2, 'tetra_z': 3.4}] + \
           [{'p_value': 0.9, 'score': 0.0, 'gc_z': 0.1, 'tetra_z': 0.1}] * 20
    out = gf.fdr_label_windows(wins, fdr=0.05, z_secondary=2.5)
    assert [w['anomalous'] for w in out[:2]] == [False, True]
    out = gf.fdr_label_windows(wins, fdr=0.05, z_secondary=0.5)
    assert [w['anomalous'] for w in out[:2]] == [True, True]
