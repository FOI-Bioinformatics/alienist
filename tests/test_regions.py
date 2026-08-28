"""Unit tests for the unified foreign-region caller (alienist/regions.py).

Pure functions only: no DIAMOND, no I/O.
"""

from alienist import regions
from alienist import global_functions as gf


# ---- merge_feature_regions -------------------------------------------------

def _feat(contig, s, e, etype, **detail):
    return {'contig': contig, 'start': s, 'end': e, 'etype': etype, **detail}


def test_merge_unions_overlapping_and_evidence_types():
    feats = [
        _feat('c1', 100, 500, 'insertion', donor='X'),
        _feat('c1', 450, 800, 'composition'),   # overlaps -> merges
        _feat('c1', 5000, 6000, 'mobility'),     # separate
        _feat('c2', 1, 100, 'unassigned'),
    ]
    merged = regions.merge_feature_regions(feats, gap=0)
    c1 = [r for r in merged if r['contig'] == 'c1']
    assert len(c1) == 2
    big = next(r for r in c1 if r['start'] == 100)
    assert big['end'] == 800
    assert big['etypes'] == ['composition', 'insertion']
    assert len(big['features']) == 2
    assert any(r['contig'] == 'c2' and r['etypes'] == ['unassigned'] for r in merged)


def test_merge_gap_joins_nearby():
    feats = [_feat('c1', 100, 500, 'composition'), _feat('c1', 900, 1200, 'composition')]
    assert len(regions.merge_feature_regions(feats, gap=0)) == 2
    assert len(regions.merge_feature_regions(feats, gap=500)) == 1


def test_merge_empty():
    assert regions.merge_feature_regions([]) == []


# ---- score_region ----------------------------------------------------------

def test_score_taxonomy_and_composition_high():
    # cross-family donor (high tax distance), confident host, strong composition z
    score, call, n, ev = regions.score_region(
        tax_distance=0.9, host_confidence='high', gc_z=4.0, tetra_z=4.0,
        mobility='', nucleotide_relation='')
    assert call == 'high' and score >= gf.STAT_PARAMS['region_high']
    assert n == 2 and 'taxonomy' in ev and 'composition' in ev


def test_score_host_confidence_damps_taxonomy():
    strong = regions.score_region(0.9, 'high', None, None, '', '')[0]
    weak = regions.score_region(0.9, 'low', None, None, '', '')[0]
    assert weak < strong, (weak, strong)


# These test the scoring LOGIC against the documented defaults (independent of any
# calibrated alienist/_calibration.json overlay), so pass _STAT_DEFAULTS explicitly.
_D = gf._STAT_DEFAULTS


def test_score_composition_only_is_capped_below_high():
    # composition on its own (no taxonomy corroboration) is a weak, high-recall signal:
    # even a very strong anomaly must not reach a 'high' call.
    score, call, n, ev = regions.score_region(
        tax_distance=None, host_confidence='', gc_z=9.0, tetra_z=9.0,
        mobility='', nucleotide_relation='', params=_D)
    assert ev == 'composition' and n == 1
    assert score == _D['region_composition_only_cap']
    assert score < _D['region_high']


def test_score_composition_plus_mobility_beats_composition_alone():
    # a compositional anomaly that ALSO carries a mobility gene (IslandPath-DIMOB rule)
    # scores strictly higher than the same anomaly alone
    alone = regions.score_region(None, '', 9.0, 9.0, '', '', params=_D)[0]
    with_mob = regions.score_region(None, '', 9.0, 9.0, 'integrase', '', params=_D)[0]
    assert with_mob > alone


def test_score_taxonomy_present_is_not_capped():
    # a known foreign donor (taxonomy) with strong composition stays a full high call
    score, call, _, _ = regions.score_region(
        tax_distance=0.9, host_confidence='high', gc_z=9.0, tetra_z=9.0,
        mobility='', nucleotide_relation='', params=_D)
    assert call == 'high' and score > _D['region_composition_only_cap']


def test_score_mobility_alone_is_not_high():
    # a corroborating signal on its own must not reach a high call
    score, call, n, ev = regions.score_region(
        tax_distance=None, host_confidence='', gc_z=None, tetra_z=None,
        mobility='transposase', nucleotide_relation='')
    assert call == 'low' and ev == 'mobility'
    assert score == gf.STAT_PARAMS['region_mobility_bonus']


def test_score_mobility_and_nucleotide_boost_a_primary_signal():
    base = regions.score_region(0.5, 'high', 2.0, 2.0, '', '', params=gf._STAT_DEFAULTS)[0]
    boosted = regions.score_region(0.5, 'high', 2.0, 2.0, 'integrase', 'foreign', params=gf._STAT_DEFAULTS)[0]
    assert boosted > base
    # both bonuses applied (below the clamp with the default weights)
    assert round(boosted - base, 4) == round(
        gf._STAT_DEFAULTS['region_mobility_bonus'] + gf._STAT_DEFAULTS['region_nucleotide_bonus'], 4)


def test_score_tsd_boosts_a_primary_signal():
    base = regions.score_region(0.5, 'high', 2.0, 2.0, '', '', params=gf._STAT_DEFAULTS)[0]
    boosted, _, _, ev = regions.score_region(0.5, 'high', 2.0, 2.0, '', '', tsd=True,
                                             params=gf._STAT_DEFAULTS)
    assert round(boosted - base, 4) == round(gf._STAT_DEFAULTS['region_tsd_bonus'], 4)
    assert 'tsd' in ev
    # a bonus alone cannot manufacture a call from nothing
    assert regions.score_region(None, '', None, None, '', '', tsd=True,
                                params=gf._STAT_DEFAULTS)[0] == gf._STAT_DEFAULTS['region_tsd_bonus']


def test_score_no_signals_is_low_zero():
    score, call, n, ev = regions.score_region(None, '', None, None, '', '')
    assert score == 0.0 and call == 'low' and n == 0 and ev == ''


def test_score_is_clamped_to_one():
    score, _, _, _ = regions.score_region(1.0, 'high', 9.0, 9.0, 'phage', 'foreign')
    assert score == 1.0


# ---- in-process parse.main() end-to-end (the detection wins) ----------------


import alienist.parse as parse
from _synth import random_dna

FRA = 'Bacteria;Proteobacteria;Gammaproteobacteria;Thiotrichales;Francisellaceae;Francisella'
BAC = 'Bacteria;Firmicutes;Bacilli;Bacillales;Bacillaceae;Bacillus'
M100 = 'M' * 100


def _row(fields):
    return '\t'.join(str(f) for f in fields)


def _read(path):
    return gf.read_tsv(path)


def test_multigene_island_becomes_a_scored_foreign_region(tmp_path):
    # A recombined Bacillus block in a Francisella contig wins its own disjoint ranges
    # -> historically only a coarse conflict row; now it is a scored foreign region.
    # Francisella is the clear host (3 genes / 900 bp) vs a Bacillus block (2 genes / 600 bp)
    blast = tmp_path / 'a.blast'
    blast.write_text('\n'.join([
        _row(['ctg', 'SECA_FRA', 99.0, 100, 0, 0, 1, 300, 1, 100, 1e-50, 200.0, '+', M100, M100]),
        _row(['ctg', 'DNAA_FRA', 99.0, 100, 0, 0, 301, 600, 1, 100, 1e-50, 200.0, '+', M100, M100]),
        _row(['ctg', 'GYRA_FRA', 99.0, 100, 0, 0, 601, 900, 1, 100, 1e-50, 200.0, '+', M100, M100]),
        _row(['ctg', 'CRYA_BAC', 97.0, 100, 0, 0, 1000, 1300, 1, 100, 1e-45, 190.0, '+', M100, M100]),
        _row(['ctg', 'CRYB_BAC', 97.0, 100, 0, 0, 1301, 1600, 1, 100, 1e-45, 190.0, '+', M100, M100]),
    ]) + '\n')
    meta = tmp_path / 'm.tsv'
    meta.write_text('id\ttaxonomy_id\torganism\torganism_classification\tsequence_length\n'
                    f'SECA_FRA\t665\tFrancisella\t{FRA}\t100\n'
                    f'DNAA_FRA\t665\tFrancisella\t{FRA}\t100\n'
                    f'GYRA_FRA\t665\tFrancisella\t{FRA}\t100\n'
                    f'CRYA_BAC\t1428\tBacillus\t{BAC}\t100\n'
                    f'CRYB_BAC\t1428\tBacillus\t{BAC}\t100\n')
    out = tmp_path / 'out'
    assert parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                       '--metadata_format', 'tsv', '--region_merge_gap', '5']) == 0
    fr = _read(str(out / 'x.foreign_regions.tsv'))
    conflict = [r for r in fr if 'conflict' in r['evidence_types'] and r['top_donor_family'] == 'Bacillaceae']
    assert conflict, f'multi-gene Bacillus island not called as a foreign region: {fr}'
    assert conflict[0]['host_family'] == 'Francisellaceae'
    assert conflict[0]['call'] in ('high', 'medium')


def test_intergenic_composition_island_becomes_a_foreign_region(tmp_path):
    # A GC-divergent non-coding block with NO protein hit: invisible to the insertion
    # path (the documented blind spot), now surfaced by the composition source.
    host_gc, island_gc = 0.35, 0.80
    seq = list(random_dna(11, 6000, gc=host_gc))
    seq[2600:3400] = list(random_dna(22, 800, gc=island_gc))   # the non-coding island
    genome = tmp_path / 'g.fasta'
    genome.write_text('>ctg\n' + ''.join(seq) + '\n')
    # a host gene aligned over 1..1200 only (gapless; nowhere near the island)
    blast = tmp_path / 'a.blast'
    blast.write_text(_row(['ctg', 'HOSTP', 99.0, 400, 0, 0, 1, 1200, 1, 400,
                           1e-50, 200.0, '+', 'M' * 400, 'M' * 400]) + '\n')
    meta = tmp_path / 'm.tsv'
    meta.write_text('id\ttaxonomy_id\torganism\torganism_classification\tsequence_length\n'
                    f'HOSTP\t665\tFrancisella\t{FRA}\t400\n')
    out = tmp_path / 'out'
    assert parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                       '--metadata_format', 'tsv', '--query', str(genome),
                       '--composition_window', '500',
                       '--composition_step', '250', '--region_merge_gap', '500']) == 0
    fr = _read(str(out / 'x.foreign_regions.tsv'))
    # a protein-free anomalous region is labelled 'unassigned' (reference-bias signal)
    comp = [r for r in fr if 'unassigned' in r['evidence_types'] or 'composition' in r['evidence_types']]
    assert comp, f'intergenic composition island not surfaced as a foreign region: {fr}'
    hit = [r for r in comp if int(r['start']) <= 3400 and int(r['end']) >= 2600]
    assert hit, f'composition region does not overlap the island 2600-3400: {comp}'
    assert 'unassigned' in hit[0]['evidence_types'], f'protein-free island should be unassigned: {hit[0]}'


def test_min_donor_identity_surfaces_a_divergent_foreign_block(tmp_path):
    # A Bacillus block matched at only ~80% identity (a species absent from the DB,
    # hit via a distant relative) is below the host's --expected_ident, so by default
    # it does not win a range. --min_donor_identity admits it as a secondary winner,
    # and it then surfaces as a foreign region.
    blast = tmp_path / 'a.blast'
    blast.write_text('\n'.join([
        _row(['ctg', 'SECA_FRA', 99.0, 100, 0, 0, 1, 300, 1, 100, 1e-50, 200.0, '+', M100, M100]),
        _row(['ctg', 'DNAA_FRA', 99.0, 100, 0, 0, 301, 600, 1, 100, 1e-50, 200.0, '+', M100, M100]),
        _row(['ctg', 'GYRA_FRA', 99.0, 100, 0, 0, 601, 900, 1, 100, 1e-50, 200.0, '+', M100, M100]),
        _row(['ctg', 'CRYA_BAC', 80.0, 100, 20, 0, 1000, 1300, 1, 100, 1e-30, 150.0, '+', M100, M100]),
        _row(['ctg', 'CRYB_BAC', 80.0, 100, 20, 0, 1301, 1600, 1, 100, 1e-30, 150.0, '+', M100, M100]),
    ]) + '\n')
    meta = tmp_path / 'm.tsv'
    meta.write_text('id\ttaxonomy_id\torganism\torganism_classification\tsequence_length\n'
                    f'SECA_FRA\t665\tFrancisella\t{FRA}\t100\n'
                    f'DNAA_FRA\t665\tFrancisella\t{FRA}\t100\n'
                    f'GYRA_FRA\t665\tFrancisella\t{FRA}\t100\n'
                    f'CRYA_BAC\t1428\tBacillus\t{BAC}\t100\n'
                    f'CRYB_BAC\t1428\tBacillus\t{BAC}\t100\n')
    base = ['-s', str(meta), '-o', str(tmp_path / 'out'), '-b', 'x', '--metadata_format', 'tsv',
            '--region_merge_gap', '5']

    # default: the 80% Bacillus block is below --expected_ident (90) -> not a winner
    assert parse.main(['-i', str(blast)] + base) == 0
    default_fr = _read(str(tmp_path / 'out' / 'x.foreign_regions.tsv'))
    assert not any(r['top_donor_family'] == 'Bacillaceae' for r in default_fr)

    # with --min_donor_identity 70 the divergent block wins its range and is reported
    out2 = tmp_path / 'out2'
    assert parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out2), '-b', 'x',
                       '--metadata_format', 'tsv', '--region_merge_gap', '5',
                       '--min_donor_identity', '70']) == 0
    fr = _read(str(out2 / 'x.foreign_regions.tsv'))
    assert any(r['top_donor_family'] == 'Bacillaceae' and 'conflict' in r['evidence_types'] for r in fr), fr


def test_same_family_paralog_yields_no_foreign_region(tmp_path):
    # A same-family insertion is native and creates no conflict -> no foreign region.
    HOST_QSEQ = 'M' * 40 + 'I' * 40 + 'M' * 40
    HOST_RSEQ = 'M' * 40 + '-' * 40 + 'M' * 40
    blast = tmp_path / 'a.blast'
    blast.write_text('\n'.join([
        _row(['ctg', 'GENE_FRA', 99.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', HOST_QSEQ, HOST_RSEQ]),
        _row(['ctg', 'PARALOG_FRA', 100.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40]),
    ]) + '\n')
    meta = tmp_path / 'm.tsv'
    meta.write_text('id\ttaxonomy_id\torganism\torganism_classification\tsequence_length\n'
                    f'GENE_FRA\t665\tFrancisella\t{FRA}\t80\n'
                    f'PARALOG_FRA\t665\tFrancisella2\t{FRA}\t40\n')
    out = tmp_path / 'out'
    assert parse.main(['-i', str(blast), '-s', str(meta), '-o', str(out), '-b', 'x',
                       '--metadata_format', 'tsv']) == 0
    fr = _read(str(out / 'x.foreign_regions.tsv'))
    assert fr == [], f'same-family paralog must not produce a foreign region: {fr}'


# ---- call_foreign_regions (pure, extracted from main) ----------------------
#
# The primary scientific output. It previously lived inside main()'s
# output-writing block, so exercising it meant running a parse and reading a TSV.

def _feature(contig, start, end, etype='insertion', **kw):
    f = {'contig': contig, 'start': start, 'end': end, 'etype': etype}
    f.update(kw)
    return f


def test_call_foreign_regions_ranks_by_confidence():
    import alienist.parse as parse
    features = [
        _feature('c1', 100, 200, tax_distance=0.9, donor_org='Bacillus',
                 donor_family='Bacillaceae'),
        _feature('c1', 5000, 5100, etype='composition', gc_z=2.0),
    ]
    host = {'c1': {'family': 'Enterobacteriaceae', 'confidence': 'high'}}
    rows, summary = parse.call_foreign_regions(features, host)

    assert len(rows) == 2 and len(summary) == 2
    confidences = [float(r[parse.FOREIGN_REGION_COLUMNS.index('confidence')]) for r in rows]
    assert confidences == sorted(confidences, reverse=True), 'rows must be ranked by confidence'
    # the taxonomy-backed region outranks the bare compositional anomaly
    assert rows[0][parse.FOREIGN_REGION_COLUMNS.index('top_donor_family')] == 'Bacillaceae'


def test_call_foreign_regions_merges_features_within_the_gap():
    import alienist.parse as parse
    features = [_feature('c1', 100, 200, tax_distance=0.9),
                _feature('c1', 260, 300, etype='composition', gc_z=3.0)]
    apart, _ = parse.call_foreign_regions(features, {}, region_merge_gap=0)
    together, _ = parse.call_foreign_regions(features, {}, region_merge_gap=100)
    assert len(apart) == 2
    assert len(together) == 1, 'features within the merge gap become one region'
    # the merged region spans both features and reports both evidence types
    row = together[0]
    assert row[parse.FOREIGN_REGION_COLUMNS.index('start')] == 100
    assert row[parse.FOREIGN_REGION_COLUMNS.index('end')] == 300
    assert set(row[parse.FOREIGN_REGION_COLUMNS.index('evidence_types')].split(',')) == \
        {'insertion', 'composition'}


def test_call_foreign_regions_takes_host_family_from_a_whole_contig_feature():
    # for a foreign contig the contig's own dominant family IS the donor, so the
    # host family has to come from the genome-level roll-up carried on the feature
    import alienist.parse as parse
    features = [_feature('c9', 1, 5000, etype='foreign_contig', tax_distance=0.8,
                         donor_family='Bacillaceae', host_family='Enterobacteriaceae')]
    rows, _ = parse.call_foreign_regions(features, {'c9': {'family': 'Bacillaceae',
                                                          'confidence': 'high'}})
    assert rows[0][parse.FOREIGN_REGION_COLUMNS.index('host_family')] == 'Enterobacteriaceae'


def test_call_foreign_regions_aggregates_the_strongest_signals():
    import alienist.parse as parse
    features = [_feature('c1', 100, 200, tax_distance=0.4, donor_family='Weak'),
                _feature('c1', 120, 220, tax_distance=0.9, donor_family='Strong'),
                _feature('c1', 130, 210, etype='composition', gc_z=1.0, tetra_z=4.0)]
    rows, _ = parse.call_foreign_regions(features, {})
    row = rows[0]
    # the most distant donor wins, and the largest |z| is reported per signal
    assert row[parse.FOREIGN_REGION_COLUMNS.index('top_donor_family')] == 'Strong'
    assert float(row[parse.FOREIGN_REGION_COLUMNS.index('tetra_z')]) == 4.0


def test_call_foreign_regions_leaves_nucleotide_columns_for_classify():
    import alienist.parse as parse
    rows, _ = parse.call_foreign_regions([_feature('c1', 1, 100, tax_distance=0.9)], {})
    assert rows[0][parse.FOREIGN_REGION_COLUMNS.index('nucleotide_taxon')] == ''
    assert rows[0][parse.FOREIGN_REGION_COLUMNS.index('nucleotide_relation')] == ''
