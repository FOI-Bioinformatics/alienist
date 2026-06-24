"""Tests for the HTML/Plotly report.

Pure data-shaping helpers are tested directly. The end-to-end HTML generation is
gated on plotly being installed (skipped otherwise).
"""

import os

import pytest

from propol import report


# ---- pure helpers (no plotly) ---------------------------------------------

def test_insertion_start_parses_coordinate():
    assert report.insertion_start('121-240') == 121
    assert report.insertion_start('') == 0
    assert report.insertion_start('bad') == 0


def test_palette_assigns_lead_colour_by_appearance_and_is_stable():
    keys = ['Francisellaceae', 'Bacillaceae', 'Francisellaceae']
    p = report._palette(keys)
    # first-appearing key gets the lead (brand) colour; distinct keys distinct colours
    assert p['Francisellaceae'] == report._PALETTE[0]
    assert p['Bacillaceae'] == report._PALETTE[1]
    assert len(set(p.values())) == 2
    # same input order -> same mapping (reproducible across runs)
    assert report._palette(keys) == p


def test_fmt_helpers():
    assert report._fmt_bp(359000) == '359,000'
    assert report._fmt_bp('x') == 'x'
    assert report._fmt_pct('0.88') == '88%'
    assert report._fmt_pct(0.4) == '40%'


def test_dominant_organism():
    rows = [
        {'name': 'Host organism', 'numBP_uniq': '100', 'family': 'F', 'query': 'ctg1'},
        {'name': 'Host organism', 'numBP_uniq': '50', 'family': 'F', 'query': 'ctg2'},
        {'name': 'Minor', 'numBP_uniq': '30', 'family': 'G', 'query': 'ctg1'},
    ]
    assert report.dominant_organism(rows) == ('Host organism', 150, 2)
    assert report.dominant_organism([]) is None


def test_organism_composition_aggregates_bp():
    rows = [
        {'name': 'Host organism', 'numBP_uniq': '100', 'family': 'Enterobacteriaceae', 'query': 'ctg1'},
        {'name': 'Host organism', 'numBP_uniq': '50', 'family': 'Enterobacteriaceae', 'query': 'ctg2'},
        {'name': 'Other', 'numBP_uniq': '30', 'family': 'Bacillaceae', 'query': 'ctg1'},
    ]
    comp = report.organism_composition(rows)
    assert comp['Host organism']['bp'] == 150
    assert comp['Host organism']['contigs'] == {'ctg1', 'ctg2'}
    assert comp['Other']['family'] == 'Bacillaceae'


def test_read_tsv_missing_file_returns_empty(tmp_path):
    assert report.read_tsv(str(tmp_path / 'nope.tsv')) == []


# ---- end-to-end HTML (needs plotly) ---------------------------------------

QUERY_HEADER = ['query', 'family', 'genus', 'lineage', 'name', 'taxid', 'assignment_iteration',
                'numBP', 'numBP_uniq', 'num_uniq_ranges', 'num_targets', 'identity_global_median',
                'identity_global_min', 'identity_global_max', 'lca', 'num_tied_candidates',
                'resolved_rank', 'assignment_confidence']
INS_HEADER = ['ins_name', 'ins_site', 'ins_loci_name', 'ins_loci_coordinates', 'ins_family',
              'ins_genus', 'ins_lineage', 'ins_organism', 'ins_taxid', 'target_family', 'target_genus',
              'target_lineage', 'target_name', 'target_taxid', 'foreign_insertion',
              'divergence_rank', 'foreign_call', 'identity_global',
              'alen_AA', 'alen_nucl', 'insertion_gc', 'host_gc', 'gc_deviation', 'tetra_deviation',
              'taxonomic_distance', 'confidence', 'call']

COMP_HEADER = ['contig', 'start', 'end', 'gc', 'gc_z', 'tetra_dev', 'tetra_z', 'score',
               'anomalous', 'overlaps_foreign_ins', 'tier']


def _write_outputs(d):
    import json
    with open(os.path.join(d, 'syn.query.tsv'), 'w') as f:
        f.write('\t'.join(QUERY_HEADER) + '\n')
        f.write('\t'.join(['ctg1', 'Enterobacteriaceae', 'Escherichia', 'Bacteria', 'Host organism',
                           '100', '0', '359', '359', '1', '1', '100.0', '100.0', '100.0', 'Bacteria', '2',
                           'genus', 'high']) + '\n')
    with open(os.path.join(d, 'syn.ins.tsv'), 'w') as f:
        f.write('\t'.join(INS_HEADER) + '\n')
        f.write('\t'.join(['FOREIGNP', 'HOSTP', 'ctg1', '121-240', 'Bacillaceae', 'Bacillus', 'Bacteria',
                           'Foreign organism', '200', 'Enterobacteriaceae', 'Escherichia', 'Bacteria',
                           'Host organism', '100', 'True', 'order', 'foreign', '98.0', '40', '120',
                           '1.0', '0.34', '0.66', '0.5', '0.83', '0.88', 'high']) + '\n')
    with open(os.path.join(d, 'syn.run_info.json'), 'w') as f:
        json.dump({'propol_version': '1.0.0', 'timestamp': '2026-06-22T00:00:00',
                   'command': ['parse', '-i', 'x.blast', '-s', 'm.tsv', '-o', 'out', '-b', 'syn'],
                   'parameters': {'metadata_format': 'tsv'},
                   'counts': {'contigs': 1, 'large_insertions_identified': 1, 'conflict_contigs': 0}}, f)


def test_build_report_end_to_end(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    out = os.path.join(d, 'syn.report.html')
    result = report.build_report(d, 'syn', out)
    assert result == out and os.path.exists(out)

    page = open(out).read()
    assert 'ProPol report' in page
    assert 'FOREIGNP' in page and 'Host organism' in page
    assert 'Organism composition' in page
    assert 'Insertion confidence' in page
    assert 'Foreign insertions' in page
    # a plotly figure was embedded
    assert 'plotly' in page.lower()
    # professional redesign elements
    assert 'Primary organism' in page                  # key-findings hero
    assert 'class="band"' in page                       # indigo header band
    assert 'badge-high' in page                          # call pill badge
    assert 'Generated by ProPol' in page                # footer
    assert 'data:image/svg+xml' in page                 # inline favicon
    assert 'Run details' in page                         # provenance command block
    assert 'hash(' not in page                           # no leftover debug
    assert '359' in page  # bp value present (formatted)


def test_report_includes_composition_track(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    # add a composition scan with one anomalous window
    with open(os.path.join(d, 'syn.composition.tsv'), 'w') as f:
        f.write('\t'.join(COMP_HEADER) + '\n')
        f.write('\t'.join(['ctg1', '1', '5000', '0.40', '0.1', '0.02', '0.1', '0.1', 'False', 'False', 'background']) + '\n')
        f.write('\t'.join(['ctg1', '20001', '25000', '0.72', '3.4', '0.18', '3.1', '3.4', 'True', 'False', 'candidate']) + '\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'Compositional anomaly scan' in page


def test_report_handles_no_insertions(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    # only a query file, no insertions
    with open(os.path.join(d, 'syn.query.tsv'), 'w') as f:
        f.write('\t'.join(QUERY_HEADER) + '\n')
        f.write('\t'.join(['ctg1', 'Enterobacteriaceae', 'Escherichia', 'Bacteria', 'Host organism',
                           '100', '0', '359', '359', '1', '1', '100.0', '100.0', '100.0', 'Bacteria', '1',
                           'genus', 'high']) + '\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'No foreign insertions detected.' in page


def test_report_shows_low_confidence_caveat(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    # a low-confidence reference-bias call (genus resolved only to family)
    with open(os.path.join(d, 'syn.query.tsv'), 'w') as f:
        f.write('\t'.join(QUERY_HEADER) + '\n')
        f.write('\t'.join(['ctg1', 'Enterobacteriaceae', 'Escherichia', 'Bacteria', 'Host organism',
                           '100', '0', '359', '359', '1', '1', '60.0', '40.0', '99.0', 'Enterobacteriaceae',
                           '40', 'family', 'low']) + '\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'low confidence' in page
    assert 'nearest reference-database relative' in page
