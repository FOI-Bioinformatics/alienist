"""Tests for the HTML/Plotly report.

Pure data-shaping helpers are tested directly. The end-to-end HTML generation is
gated on plotly being installed (skipped otherwise).
"""

import os

import pytest

from alienist import report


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
              'alen_AA', 'alen_nucl', 'insertion_gc', 'host_gc', 'gc_deviation', 'tetra_zscore',
              'taxonomic_distance', 'confidence', 'call', 'n_signals', 'evidence', 'mobility_evidence',
              'flank_direct_repeat', 'codon_bias']

COMP_HEADER = ['contig', 'start', 'end', 'gc', 'gc_z', 'tetra_dev', 'tetra_z', 'score',
               'p_value', 'q_value', 'anomalous', 'overlaps_foreign_ins', 'overlaps_mobility', 'tier', 'reason']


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
                           '1.0', '0.34', '0.66', '3.2', '0.83', '0.88', 'high', '3',
                           'taxonomy,composition,quality', '', '6', '0.42']) + '\n')
    with open(os.path.join(d, 'syn.run_info.json'), 'w') as f:
        json.dump({'alienist_version': '1.0.0', 'timestamp_utc': '2026-06-22T00:00:00Z',
                   'command': ['parse', '-i', 'x.blast', '-s', 'm.tsv', '-o', 'out', '-b', 'syn'],
                   'parameters': {'metadata_format': 'tsv'},
                   'input_alignment': {'path': 'x.blast', 'size_bytes': 10, 'sha256': 'abcdef1234567890' * 4},
                   'alignment_provenance': {'diamond_version': '2.1.19'},
                   'environment': {'python': '3.11.0', 'platform': 'test', 'git_commit': 'deadbeef'},
                   'execution_mode': 'sequential',
                   'counts': {'contigs': 1, 'large_insertions_identified': 1, 'conflict_contigs': 0}}, f)


def test_build_report_end_to_end(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    out = os.path.join(d, 'syn.report.html')
    result = report.build_report(d, 'syn', out)
    assert result == out and os.path.exists(out)

    page = open(out).read()
    assert 'Alienist report' in page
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
    assert 'Generated by Alienist' in page                # footer
    assert 'data:image/svg+xml' in page                 # inline favicon
    assert 'Run details' in page                         # provenance command block
    assert 'sha256:abcdef123456' in page                 # input checksum surfaced
    assert 'DIAMOND version: 2.1.19' in page              # alignment provenance surfaced
    assert 'hash(' not in page                           # no leftover debug
    assert '359' in page  # bp value present (formatted)
    # rigor content: methods/glossary + per-insertion evidence breakdown
    assert 'Methods, glossary' in page                   # methods & caveats panel
    assert 'heuristic evidence index' in page            # honest definition of confidence
    assert 'taxonomy, composition, quality' in page      # evidence signals surfaced
    assert 'comp. q' in page                              # composition q-value column
    # offline by default: plotly.js embedded, not a CDN <script src>
    assert '<script src="https://cdn.plot.ly' not in page


def test_report_includes_composition_track(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    # add a composition scan with one anomalous window
    with open(os.path.join(d, 'syn.composition.tsv'), 'w') as f:
        f.write('\t'.join(COMP_HEADER) + '\n')
        f.write('\t'.join(['ctg1', '1', '5000', '0.40', '0.1', '0.02', '0.1', '0.1', '0.9', '0.95', 'False', 'False', 'False', 'background', 'ok']) + '\n')
        f.write('\t'.join(['ctg1', '20001', '25000', '0.72', '3.4', '0.18', '3.1', '3.4', '0.0007', '0.01', 'True', 'False', 'False', 'candidate', 'ok']) + '\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'Compositional anomaly scan' in page


def test_composition_track_multi_contig_labels_each_contig():
    # with >1 contig the track lays them end-to-end and labels each on the x-axis,
    # so a point's contig is unambiguous (the reported bug: a single shared axis)
    plotly = pytest.importorskip('plotly')
    import plotly.graph_objects as go
    comp = [
        {'contig': 'NZ_ctg018', 'start': '1', 'end': '5000', 'score': '4.0', 'tier': 'candidate'},
        {'contig': 'NZ_ctg018', 'start': '5001', 'end': '10000', 'score': '1.0', 'tier': 'background'},
        {'contig': 'NZ_ctg019', 'start': '1', 'end': '5000', 'score': '3.5', 'tier': 'strong'},
        {'contig': 'NZ_ctg019', 'start': '40001', 'end': '45000', 'score': '3.0', 'tier': 'candidate'},
    ]
    fig = report._composition_track_figure(go, comp)
    xa = fig.layout.xaxis
    # one distinct tick label per contig (so a point's contig is identifiable)
    assert len(xa.ticktext) == 2 and len(set(xa.ticktext)) == 2
    # contigs laid end-to-end: the second contig's tick centre sits past the first
    assert xa.tickvals[1] > xa.tickvals[0] > 0
    # ctg019's window at position 1 must not collide with ctg018's window at position 1:
    # find the strong marker (ctg019 start=1) and confirm its x is offset past ctg018
    strong = next(t for t in fig.data if getattr(t, 'name', '') == 'anomalous + foreign hit')
    assert min(strong.x) > 10000   # ctg018 extends to 10000, so ctg019:1 is offset beyond it


def test_report_untestable_contig_does_not_crash(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    # an untestable contig carries empty stats; the track must skip it cleanly
    with open(os.path.join(d, 'syn.composition.tsv'), 'w') as f:
        f.write('\t'.join(COMP_HEADER) + '\n')
        f.write('\t'.join(['ctg2', '', '', '', '', '', '', '', '', '', 'False', 'False', 'False', 'untestable', 'too_short']) + '\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    assert os.path.exists(out)


def test_report_includes_foreign_regions(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    with open(os.path.join(d, 'syn.foreign_regions.tsv'), 'w') as f:
        f.write('contig\tstart\tend\tlength\tevidence_types\tn_evidence\ttop_donor_organism\t'
                'top_donor_family\thost_family\thost_confidence\tgc_z\ttetra_z\tmobility\t'
                'tsd\tnucleotide_taxon\tnucleotide_relation\ttaxonomic_distance\tconfidence\tcall\n')
        f.write('ctg1\t700\t1300\t601\tconflict\t1\tBacillus\tBacillaceae\tFrancisellaceae\thigh\t\t\t\t\t\t\t0.83\t0.83\thigh\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'Foreign regions' in page
    assert 'Bacillus' in page                 # donor organism surfaced
    assert 'Francisellaceae' in page           # host family surfaced
    # the report leads with the region call, not the (0) protein-insertion count
    assert 'Foreign regions called' in page    # stat card
    assert 'foreign region' in page.lower()    # hero headline noun


def test_report_hero_leads_with_regions_not_insertions(tmp_path):
    # a case with a called foreign REGION but zero protein foreign_insertions must not
    # headline "0 foreign" (the non-coding-island / CRISPR-conflict failure mode)
    pytest.importorskip('plotly')
    d = str(tmp_path)
    with open(os.path.join(d, 'syn.query.tsv'), 'w') as f:
        f.write('\t'.join(QUERY_HEADER) + '\n')
        f.write('\t'.join(['ctg1', 'Enterobacteriaceae', 'Escherichia', 'Bacteria', 'Host organism',
                           '100', '0', '359', '359', '1', '1', '100.0', '100.0', '100.0', 'Bacteria', '1',
                           'genus', 'high']) + '\n')
    with open(os.path.join(d, 'syn.foreign_regions.tsv'), 'w') as f:
        f.write('contig\tstart\tend\tlength\tevidence_types\tn_evidence\ttop_donor_organism\t'
                'top_donor_family\thost_family\thost_confidence\tgc_z\ttetra_z\tmobility\t'
                'tsd\tnucleotide_taxon\tnucleotide_relation\ttaxonomic_distance\tconfidence\tcall\n')
        f.write('ctg1\t100\t9000\t8900\tcomposition,conflict\t2\tStreptococcus\tStreptococcaceae\t'
                'Enterobacteriaceae\thigh\t\t\t\t\t\t\t0.91\t0.91\thigh\n')      # a real region
        f.write('ctg1\t20000\t25000\t5000\tunassigned\t1\t\t\tEnterobacteriaceae\thigh\t3\t3\t\t\t\t\t\t0.3\tlow\n')  # low candidate
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    # hero headlines 1 foreign region called (of 2 candidates), NOT "0 foreign insertions"
    assert 'hero-fnum">1</div>' in page
    assert 'foreign region' in page.lower()
    assert 'of 2 candidate region' in page
    assert 'Streptococcus' in page


def test_report_includes_region_taxonomy(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    with open(os.path.join(d, 'syn.region_taxonomy.tsv'), 'w') as f:
        f.write('contig\tstart\tend\tlength\tsources\tassigned_taxon\tf_match\thost_relation\treason\n')
        f.write('ctg1\t60001\t66000\t6000\tins\tBacillus subtilis DONOR\t0.06\tforeign\tok\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'Foreign DNA by nucleotide layer' in page
    assert 'Bacillus subtilis DONOR' in page
    assert 'Nucleotide layer' in page  # glossary entry
    # f_match is the fraction of the reference, not containment of the region
    assert '<th>fraction of reference</th>' in page
    assert '<th>shared bp</th>' in page
    assert '<th>containment</th>' not in page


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
    # the empty insertion section reassures + cross-references, not a bare "none"
    assert 'No foreign <b>protein</b> was found inserted' in page
    assert 'still appears under <b>Foreign regions</b> above' in page
    # the report frames the component sections as evidence behind the primary result
    assert 'Evidence detail' in page


def test_report_evidence_key_maps_types_to_sections(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    with open(os.path.join(d, 'syn.foreign_regions.tsv'), 'w') as f:
        f.write('contig\tstart\tend\tlength\tevidence_types\tn_evidence\ttop_donor_organism\t'
                'top_donor_family\thost_family\thost_confidence\tgc_z\ttetra_z\tmobility\t'
                'tsd\tnucleotide_taxon\tnucleotide_relation\ttaxonomic_distance\tconfidence\tcall\n')
        f.write('ctg1\t700\t1300\t601\tconflict\t1\tBacillus\tBacillaceae\tFrancisellaceae\thigh\t\t\t\t\t\t\t0.83\t0.83\thigh\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    # the evidence-type key explains each evidence value and where it is detailed
    assert 'Evidence types' in page
    assert 'ekey-tag' in page
    for tag in ('insertion', 'conflict', 'composition', 'unassigned', 'mobility'):
        assert f'>{tag}</span>' in page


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


def test_report_missing_basename_errors_instead_of_empty_report(tmp_path):
    # a typo'd basename must not produce a valid-looking empty report
    pytest.importorskip('plotly')
    rc = report.main(['-i', str(tmp_path), '-b', 'nosuchbasename'])
    assert rc == 1
    assert not (tmp_path / 'nosuchbasename.report.html').exists()


def _table_cells(html):
    """(headers, first-data-row cells as text) from the first <table> in `html`.

    Lets a report test assert that a value is in the RIGHT COLUMN. `'foreign' in
    html` also passes on the "Foreign regions" heading, and `'TSD' in html`
    passes on the header alone while the cell is empty -- neither distinguishes
    a rendered column from an absent one.
    """
    from html.parser import HTMLParser

    class _P(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.head, self.body, self.cur, self.cell = [], [], None, None

        def handle_starttag(self, tag, attrs):
            if tag in ('th', 'td'):
                self.cell = []
            elif tag == 'tr':
                self.cur = []

        def handle_endtag(self, tag):
            if tag in ('th', 'td') and self.cell is not None:
                (self.cur if self.cur is not None else []).append(
                    ''.join(self.cell).strip())
                self.cell = None
            elif tag == 'tr' and self.cur is not None:
                (self.head if not self.head else self.body).append(self.cur)
                self.cur = None

        def handle_data(self, data):
            if self.cell is not None:
                self.cell.append(data)

    p = _P()
    p.feed(html)
    return (p.head[0] if p.head else []), (p.body[0] if p.body else [])


def test_foreign_regions_table_shows_tsd_and_nucleotide_columns():
    rows = [{'call': 'high', 'contig': 'c1', 'start': '100', 'end': '900',
             'length': '801', 'evidence_types': 'insertion', 'top_donor_organism': 'Bacillus',
             'host_family': 'Enterobacteriaceae', 'gc_z': '3.2', 'tetra_z': '',
             'mobility': '', 'tsd': 'yes', 'nucleotide_taxon': 'Bacillus phage SPP1',
             'nucleotide_relation': 'foreign', 'confidence': '0.8'}]
    html = report._foreign_regions_table(rows)
    headers, cells = _table_cells(html)
    assert 'TSD' in headers and 'nucleotide' in headers
    by_col = dict(zip(headers, cells))
    # the values land in their own columns, not merely somewhere on the page
    assert by_col['TSD'] == 'yes'
    assert by_col['nucleotide'] == 'Bacillus phage SPP1 (foreign)'
    assert by_col['donor'] == 'Bacillus'

    # negative control: with no TSD and no nucleotide call the columns render
    # empty rather than carrying the previous row's values
    blank = dict(rows[0], tsd='', nucleotide_taxon='', nucleotide_relation='')
    _h, blank_cells = _table_cells(report._foreign_regions_table([blank]))
    blank_by_col = dict(zip(_h, blank_cells))
    assert 'yes' not in blank_by_col['TSD']
    assert 'SPP1' not in blank_by_col['nucleotide']


def test_foreign_table_shows_tsd_and_codon_bias():
    rows = [{'foreign_insertion': 'True', 'call': 'high', 'ins_name': 'AMPC',
             'ins_site': 'HOSTP', 'ins_loci_name': 'c1', 'ins_loci_coordinates': '10-500',
             'ins_organism': 'E. coli', 'confidence': '0.9', 'evidence': 'taxonomy',
             'n_signals': '1', 'mobility_evidence': '', 'flank_direct_repeat': '6',
             'gc_deviation': '0.1', 'codon_bias': '0.42', 'taxonomic_distance': '0.8'}]
    html = report._foreign_table(rows)
    headers, cells = _table_cells(html)
    by_col = dict(zip(headers, cells))
    tsd_col = [h for h in headers if 'TSD' in h or 'repeat' in h.lower()]
    codon_col = [h for h in headers if 'codon' in h.lower()]
    assert tsd_col and codon_col, headers
    assert '6' in by_col[tsd_col[0]]
    assert '0.42' in by_col[codon_col[0]]


def test_provenance_row_explains_a_skipped_checksum():
    # a >5 GiB input has its checksum deliberately skipped; rendering nothing at
    # all makes the report look as if provenance had never been enabled
    line = report._prov_line('metadata database', {
        'path': '/db/trembl.sql', 'size_bytes': 10 * 1024 ** 3, 'sha256': None,
        'sha256_skipped_reason': 'file exceeds checksum size limit (5368709120 bytes)'})
    assert 'skipped' in line and 'checksum size limit' in line


def test_provenance_row_shows_the_checksum_when_present():
    line = report._prov_line('query', {
        'path': '/q.fasta', 'size_bytes': 100, 'sha256': 'abcdef0123456789' * 4,
        'sha256_skipped_reason': None})
    assert 'sha256:abcdef012345' in line


def test_report_fixtures_match_the_real_output_schema():
    # These fixtures drifted: INS_HEADER was missing flank_direct_repeat and
    # codon_bias, and the region fixtures used a header no version ever wrote, so
    # the report was validated against a schema parse does not produce. Compare
    # against the committed golden headers, which come from a real parse run.
    import os
    golden = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'golden')
    ins_golden = open(os.path.join(golden, 'identified_insertion', 'ins.tsv')).readline()
    assert INS_HEADER == ins_golden.rstrip('\n').split('\t'), \
        'test_report INS_HEADER has drifted from what parse writes'

    fr_golden = open(os.path.join(golden, 'identified_insertion',
                                  'foreign_regions.tsv')).readline().rstrip('\n').split('\t')
    # the fixtures write this header inline; check the columns the report reads
    for column in ('tsd', 'nucleotide_taxon', 'nucleotide_relation'):
        assert column in fr_golden, f'{column} missing from the real region header'


def test_plotly_hover_text_and_tick_labels_are_escaped():
    # Plotly renders hover text, category labels and tick labels as HTML in the
    # browser, so a contig or protein name carrying markup (from a FASTA header or
    # metadata) was injected into the tooltip unescaped while the tables escaped
    # it. The page source does not show this -- plotly's JSON export encodes '<'
    # as \u003c -- so the figure traces are inspected directly.
    go = pytest.importorskip('plotly.graph_objects')
    hostile = '<img src=x onerror=alert(1)>'
    esc = '&lt;img src=x onerror=alert(1)&gt;'
    ins = [{'ins_name': f'P{hostile}', 'ins_site': 'HOSTP', 'ins_loci_name': hostile,
            'ins_loci_coordinates': '121-240', 'taxonomic_distance': '1.0', 'confidence': '0.8',
            'call': 'high', 'gc_deviation': '0.1', 'foreign_insertion': 'True'}]
    fig = report._confidence_figure(go, ins)
    assert all(hostile not in t and esc in t for t in fig.data[0].text)
    fig = report._location_figure(go, ins)
    assert all(hostile not in t and esc in t for t in fig.data[0].text)
    assert all(hostile not in y and esc in y for y in fig.data[0].y)
    comp = [{'contig': c, 'start': str(i * 1000), 'end': str(i * 1000 + 999), 'score': '0.2',
             'tier': 'strong'} for c in (hostile, 'other') for i in range(3)]
    fig = report._composition_track_figure(go, comp)
    texts = [t for tr in fig.data if tr.text is not None for t in tr.text]
    assert texts and all(hostile not in t for t in texts) and any(esc in t for t in texts)
    ticks = fig.layout.xaxis.ticktext
    assert ticks and all(hostile not in t for t in ticks)
    # organism composition bar: organism names are category labels, families hover data
    q = [{'query': 'c1', 'name': f'Org {hostile}', 'family': f'Fam {hostile}', 'numBP_uniq': '1000'}]
    fig = report._composition_figure(go, q)
    assert all(hostile not in y and esc in y for y in fig.data[0].y)
    assert all(hostile not in cd[0] for cd in fig.data[0].customdata)


def test_an_undefined_taxonomic_distance_is_not_plotted_at_zero():
    """Audit 2026-11-01 L1: a blank distance ("no evidence") was plotted at x=0,
    which reads as an identical lineage."""
    go = pytest.importorskip('plotly.graph_objects')
    ins = [{'ins_name': 'A', 'ins_site': 'H', 'ins_loci_name': 'c', 'taxonomic_distance': '',
            'confidence': '0.5', 'call': 'medium'},
           {'ins_name': 'B', 'ins_site': 'H', 'ins_loci_name': 'c', 'taxonomic_distance': '0.8',
            'confidence': '0.7', 'call': 'medium'}]
    fig = report._confidence_figure(go, ins)
    xs = [x for trace in fig.data for x in (trace.x or ())]
    assert xs == [0.8]


def test_report_shows_a_nonhost_match_below_a_host_top_match(tmp_path):
    pytest.importorskip('plotly')
    d = str(tmp_path)
    _write_outputs(d)
    with open(os.path.join(d, 'syn.region_taxonomy.tsv'), 'w') as f:
        f.write('contig\tstart\tend\tlength\tsources\tassigned_taxon\tf_match\thost_relation\t'
                'nonhost_taxon\tnonhost_bp\treason\n')
        f.write('ctg1\t60001\t66000\t6000\tcomp\tFrancisella tularensis\t0.003\thost\t'
                'Leclercia adecarboxylata\t1000\tok\n')
    out = os.path.join(d, 'syn.report.html')
    report.build_report(d, 'syn', out)
    page = open(out).read()
    assert 'Leclercia adecarboxylata' in page
    assert '~1000 bp' in page
