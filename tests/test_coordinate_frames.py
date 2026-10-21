"""Insertion coordinate correctness: content frame vs MSA frame vs donor HSP.

The insertion caller computes drift-free content coordinates for every gap
feature, but historically only the GC extraction used them: the donor search,
the within-window identity walk, the .ins_regions.tsv ROIs, and the TSD /
codon-bias / region spans used the MSA-column frame (which shifts 3 nt per
upstream query gap in the HSP) or the donor HSP's own span (which describes
where the donor protein aligned, not the element boundaries). These tests
plant query gaps upstream of the element and partial-donor HSPs so the frames
disagree, then assert every reported coordinate is the true element span.
Hand-built alignments; no DIAMOND.
"""

import os

from _synth import InsertionCase, Organism

ECO = Organism('Escherichia coli', 100,
               ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria',
                'Enterobacterales', 'Enterobacteriaceae', 'Escherichia'])
BAC = Organism('Bacillus subtilis', 200,
               ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales',
                'Bacillaceae', 'Bacillus'])

ELEMENT = (121, 240)   # the planted element span for q0=1


def _coords(row):
    s, e = row['ins_loci_coordinates'].split('-')
    return int(s), int(e)


def test_insertion_coordinates_are_drift_free(tmp_path):
    # 5 upstream query gaps: the MSA frame is shifted +15 nt; every reported
    # coordinate must still be the true element span
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', ECO, 'DONORP', BAC, upstream_query_gaps=5)
    out = case.run(str(tmp_path))
    row = out.insertion('DONORP')
    assert row is not None
    assert _coords(row) == ELEMENT


def test_donor_found_despite_upstream_query_gaps(tmp_path):
    # 45 upstream query gaps shift the MSA frame +135 nt -- beyond the element
    # entirely, so the old MSA-frame donor-search window missed the donor
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', ECO, 'DONORP', BAC, upstream_query_gaps=45)
    out = case.run(str(tmp_path))
    row = out.insertion('DONORP')
    assert row is not None, 'donor not identified: the search window drifted off the element'
    assert _coords(row) == ELEMENT
    # a fully-matching donor scores ~100% within the window, and never >100
    assert 0 < float(row['identity_global']) <= 100.0


def test_ins_regions_rois_use_content_coordinates(tmp_path):
    # unidentified insertion: the ROI handed to screen's sensitive pass must be
    # the true element span, not the MSA frame (+15 nt here)
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', ECO, 'DONORP', BAC,
                       upstream_query_gaps=5, identified=False)
    out = case.run(str(tmp_path), extra_args=['--emit_ins_regions'])
    roi_path = os.path.join(out.dir, out.base + '.ins_regions.tsv')
    rows = [ln.rstrip('\n').split('\t') for ln in open(roi_path)][1:]
    assert rows, 'expected an unidentified-insertion ROI'
    assert (int(rows[0][1]), int(rows[0][2])) == ELEMENT
    # .calls.tsv reports the same span for the unidentified large insertion
    ins_calls = [c for c in out.calls if c['type'] == 'INS_large' and c['coord_system'] == 'query']
    assert any((int(c['start']), int(c['end'])) == ELEMENT for c in ins_calls)


def test_tsd_detected_at_element_boundaries(tmp_path):
    # the donor aligns to only codons 10..29 of the element, so the donor HSP
    # (151..210) sits inside the element; the TSD flanks the ELEMENT (121/240).
    # Keying TSD detection to the donor HSP finds nothing (or noise).
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', ECO, 'DONORP', BAC,
                       plant_tsd='GTCAGC', donor_codons=(10, 20))
    out = case.run(str(tmp_path))
    row = out.insertion('DONORP')
    assert row is not None
    assert _coords(row) == ELEMENT, 'coordinates must be the element, not the donor HSP'
    assert row['flank_direct_repeat'] not in ('', '0'), \
        'planted target-site duplication at the element boundaries not detected'
    assert int(row['flank_direct_repeat']) == 6
    region = next(r for r in out.foreign_regions if 'insertion' in r.get('evidence_types', ''))
    assert region['tsd'] == 'yes', 'a 6 bp repeat is above tsd_min_length and counts as evidence'


def test_short_direct_repeat_is_reported_but_not_region_evidence(tmp_path):
    # a 3 bp flanking repeat arises by chance in about 1 insert in 40, so it is
    # written to .ins.tsv as an observation but does not flag the region or add
    # the TSD bonus (F19)
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', ECO, 'DONORP', BAC,
                       plant_tsd='GTC', donor_codons=(10, 20))
    out = case.run(str(tmp_path))
    row = out.insertion('DONORP')
    assert row is not None and int(row['flank_direct_repeat']) == 3
    region = next(r for r in out.foreign_regions if 'insertion' in r.get('evidence_types', ''))
    assert region['tsd'] == ''
    assert 'tsd' not in region.get('evidence_types', '')


def test_foreign_region_span_matches_ins_span(tmp_path):
    # cross-file consistency: the region caller's insertion feature must carry
    # the same span as .ins.tsv
    case = InsertionCase()
    case.add_insertion('ctg1', 'HOSTP', ECO, 'DONORP', BAC,
                       upstream_query_gaps=5, ins_gc=0.62)
    out = case.run(str(tmp_path))
    row = out.insertion('DONORP')
    assert _coords(row) == ELEMENT
    ins_regions = [r for r in out.foreign_regions if 'insertion' in r.get('evidence_types', '')]
    assert ins_regions, 'expected a foreign region seeded by the insertion'
    spans = {(int(r['start']), int(r['end'])) for r in ins_regions}
    assert ELEMENT in spans
