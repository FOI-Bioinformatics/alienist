"""Tests for the nucleotide taxonomic layer (alienist/classify.py).

Pure ROI-handling functions are tested directly. The end-to-end sourmash
classification is gated on the `sourmash` CLI being installed (skipped otherwise).
"""

import os
import random
import subprocess

import pytest

from alienist import classify


# ---- pure ROI functions ----------------------------------------------------

def test_read_ins_regions(tmp_path):
    p = tmp_path / 'x.ins_regions.tsv'
    p.write_text('contig\tstart\tend\nctg1\t100\t500\nctg2\t10\t20\n')
    assert classify.read_ins_regions(str(p)) == [('ctg1', 100, 500, 'ins'), ('ctg2', 10, 20, 'ins')]
    assert classify.read_ins_regions(str(tmp_path / 'nope.tsv')) == []


def test_read_anomalous_windows(tmp_path):
    p = tmp_path / 'x.composition.tsv'
    p.write_text('contig\tstart\tend\tanomalous\n'
                 'ctg1\t1\t5000\tTrue\n'
                 'ctg1\t5001\t10000\tFalse\n'
                 'ctg2\t1\t5000\tTrue\n')
    rois = classify.read_anomalous_windows(str(p))
    assert rois == [('ctg1', 1, 5000, 'comp'), ('ctg2', 1, 5000, 'comp')]


def test_merge_regions_unions_adjacent_and_sources():
    regions = [('c1', 100, 500, 'ins'), ('c1', 450, 800, 'comp'),  # overlap -> merge
               ('c1', 6000, 7000, 'comp'),                          # separate
               ('c2', 1, 100, 'ins')]
    merged = classify.merge_regions(regions, gap=0)
    assert ('c1', 100, 800, 'comp,ins') in merged
    assert ('c1', 6000, 7000, 'comp') in merged
    assert ('c2', 1, 100, 'ins') in merged


def test_merge_regions_gap():
    regions = [('c1', 100, 500, 'ins'), ('c1', 1000, 1500, 'ins')]
    assert len(classify.merge_regions(regions, gap=0)) == 2
    assert len(classify.merge_regions(regions, gap=600)) == 1  # within gap -> merged


def test_is_foreign_to_host():
    host = {'escherichia'}
    assert classify.is_foreign_to_host('Bacillus subtilis str 168', host) == 'foreign'
    assert classify.is_foreign_to_host('Escherichia coli O157', host) == 'host'
    assert classify.is_foreign_to_host('', host) == ''
    assert classify.is_foreign_to_host('Bacillus', set()) == ''


def test_host_relation_ignores_rank_and_qualifier_words():
    """Audit A3: 'subsp.' and 'strain' in the host name made unrelated taxa
    'host' under the old any-shared-token rule."""
    host = classify.taxon_genus('Francisella tularensis subsp. holarctica (strain LVS)')
    assert host == 'francisella'
    assert classify.is_foreign_to_host('Bacillus subtilis subsp. subtilis', {host}) == 'foreign'
    assert classify.is_foreign_to_host(
        'GCF_000006945.2 Salmonella enterica subsp. enterica serovar Typhimurium str. LT2 '
        'strain=LT2, ASM694v2', {host}) == 'foreign'
    assert classify.is_foreign_to_host('Francisella philomiragia', {host}) == 'host'
    # no recognisable genus: undetermined, not foreign
    assert classify.is_foreign_to_host('uncultured bacterium', {host}) == ''


@pytest.mark.parametrize('name, genus', [
    # a genus is capitalised; lower-case descriptors are not genera
    ('GCA_001857805.1 uncultured human fecal virus', None),
    ('crAssphage cr1', None),
    # family, subfamily and order names are not genera
    ('GCA_948282655.1 Myoviridae environmental samples', None),
    ('uncultured Caudovirales phage', None),
    ('Enterobacteriaceae bacterium', None),
    ('GCA_900291425.1 Bacteriophage sp.', None),
    # unchanged
    ('[Clostridium] difficile 630', 'clostridium'),
    ('Candidatus Pelagibacter ubique', 'pelagibacter'),
    ('Streptococcus satellite phage Javan607', 'streptococcus'),
    ('NC_001416.1 Escherichia phage Lambda, complete genome', 'escherichia'),
])
def test_taxon_genus_needs_a_capitalised_genus_name(name, genus):
    """'uncultured human fecal virus' read as genus 'human' (NCBI-viruses 2025.01), so
    on any host its match was foreign by the genus rule."""
    assert classify.taxon_genus(name) == genus


def test_a_phage_named_after_the_host_is_foreign():
    """Phage carry the host genus in their name; the prophage case the viral
    database exists for could never be called foreign by a token rule."""
    assert classify.is_foreign_to_host('NC_001416.1 Escherichia phage Lambda, complete genome',
                                       {'escherichia'}) == 'foreign'
    assert classify.is_viral_name('Bacillus virus phi29')


def test_host_tokens_is_the_dominant_organism_genus(tmp_path):
    q = tmp_path / 'x.query.tsv'
    q.write_text('query\tname\tnumBP_uniq\n'
                 'c1\tFrancisella tularensis subsp. holarctica (strain LVS)\t900000\n'
                 'c1\tEscherichia coli (strain K12)\t3000\n')
    assert classify._host_tokens(str(q)) == {'francisella'}


def test_duplicate_region_sequences_are_sketched_once_and_share_the_result():
    """Audit B5: two copies of one IS element sketch to the same md5, and
    `sourmash multigather -U` names outputs by md5 -> 'detected overwritten
    outputs', the whole run failed."""
    seq = 'ACGT' * 500
    genome = 'TTTT' * 100 + seq + 'GGGG' * 100 + seq + 'CCCC' * 100
    regions = [('c1', 401, 2400, 'ins'), ('c1', 2801, 4800, 'ins'), ('c1', 1, 400, 'comp'),
               ('c2', 1, 10, 'ins')]
    untested, entries, name_to_region, aliases = classify._regions_to_sketch(
        regions, {'c1': genome}, min_len=100)
    assert [n for n, _ in entries] == ['c1:401-2400', 'c1:1-400']
    assert aliases == {'c1:2801-4800': 'c1:401-2400'}
    assert set(name_to_region) == {'c1:401-2400', 'c1:2801-4800', 'c1:1-400'}
    assert [u['reason'] for u in untested] == ['too_short_or_missing']


# ---- end-to-end (needs sourmash CLI) ---------------------------------------

def _dna(n, seed):
    r = random.Random(seed)
    return ''.join(r.choice('ACGT') for _ in range(n))


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_regions_with_different_sequence_but_the_same_sketch_both_get_the_result(tmp_path):
    """Two near-identical prophage copies in Clostridioides difficile 630 differ only
    outside the sampled k-mers: the sequence check sketches both, they share an md5,
    and `multigather -U` stopped the run with 'detected overwritten outputs'."""
    sourmash = pytest.importorskip('sourmash')
    scaled = 1000
    element = _dna(8000, 11)

    def hashes(seq):
        mh = sourmash.MinHash(n=0, ksize=31, scaled=scaled)
        mh.add_sequence(seq)
        return set(mh.hashes)

    ref = hashes(element)
    assert ref
    for p in range(100, len(element) - 100, 37):
        variant = element[:p] + ('A' if element[p] != 'A' else 'C') + element[p + 1:]
        if hashes(variant) == ref:
            break
    else:
        pytest.fail('no single-base change kept the sketch')
    genome = _dna(3000, 12) + element + _dna(3000, 13) + variant + _dna(3000, 14)
    s1, s2 = 3001, 3000 + len(element) + 3000 + 1

    fasta = tmp_path / 'ref.fasta'; fasta.write_text(f'>p\n{element}\n')
    db = tmp_path / 'db.zip'
    subprocess.run(['sourmash', 'sketch', 'dna', '-p', f'k=31,scaled={scaled}', str(fasta),
                    '--name', 'Bacillus phage ELEMENT', '-o', str(db)], check=True, capture_output=True)
    regions = [('c1', s1, s1 + len(element) - 1, 'comp'), ('c1', s2, s2 + len(element) - 1, 'comp')]
    results = classify.classify_regions(regions, {'c1': genome}, str(db), ksize=31,
                                        scaled=scaled, min_len=0)
    assert [r['reason'] for r in results] == ['ok', 'ok']
    assert all(r['assigned_taxon'] == 'Bacillus phage ELEMENT' for r in results)


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_classify_names_foreign_donor(tmp_path):
    host = _dna(120000, 1)
    donor = _dna(80000, 2)
    island = donor[10000:16000]
    asm = host[:60000] + island + host[60000:]

    refA = tmp_path / 'refA.fasta'; refA.write_text(f'>A\n{host}\n')
    refB = tmp_path / 'refB.fasta'; refB.write_text(f'>B\n{donor}\n')
    db = tmp_path / 'refdb.zip'
    for ref, name, sig in ((refA, 'Escherichia coli HOST', 'a.sig'), (refB, 'Bacillus subtilis DONOR', 'b.sig')):
        subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=31,scaled=200', str(ref),
                        '--name', name, '-o', str(tmp_path / sig)], check=True, capture_output=True)
    subprocess.run(['sourmash', 'sig', 'cat', str(tmp_path / 'a.sig'), str(tmp_path / 'b.sig'),
                    '-o', str(db)], check=True, capture_output=True)

    query_index = {'ctg1': asm}
    regions = [('ctg1', 60001, 66000, 'ins')]
    results = classify.classify_regions(regions, query_index, str(db), ksize=31, scaled=200, min_len=2000)
    assert len(results) == 1
    r = results[0]
    assert r['reason'] == 'ok'
    assert 'Bacillus' in r['assigned_taxon']                 # correct donor named
    assert classify.is_foreign_to_host(r['assigned_taxon'], {'escherichia', 'coli'}) == 'foreign'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_classify_searches_multiple_databases(tmp_path):
    # the donor lives in a SECOND database (e.g. GTDB + NCBI-viruses); gather must find
    # it across both. Mirrors searching a bacterial and a viral DB together.
    host = _dna(120000, 5)
    donor = _dna(80000, 6)
    asm = host[:60000] + donor[10000:16000] + host[60000:]
    db_host, db_donor = tmp_path / 'host.zip', tmp_path / 'donor.zip'
    for ref, name, out in ((host, 'Host sp', db_host), (donor, 'Donor sp', db_donor)):
        fa = tmp_path / (name.replace(' ', '_') + '.fa'); fa.write_text(f'>x\n{ref}\n')
        sig = str(fa) + '.sig'
        subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=31,scaled=200', str(fa),
                        '--name', name, '-o', sig], check=True, capture_output=True)
        subprocess.run(['sourmash', 'sig', 'cat', sig, '-o', str(out)], check=True, capture_output=True)
    results = classify.classify_regions([('ctg1', 60001, 66000, 'ins')], {'ctg1': asm},
                                        [str(db_host), str(db_donor)], scaled=200, min_len=2000)
    assert results[0]['reason'] == 'ok' and 'Donor' in results[0]['assigned_taxon']


def test_backfill_foreign_regions_rescores_rows(tmp_path):
    # parse writes empty nucleotide columns; classify back-populates them and
    # re-scores, so the nucleotide bonus can actually fire
    from alienist.classify import backfill_foreign_regions
    from alienist import regions as regions_module
    header = ['contig', 'start', 'end', 'length', 'evidence_types', 'n_evidence',
              'top_donor_organism', 'top_donor_family', 'host_family', 'host_confidence',
              'gc_z', 'tetra_z', 'mobility', 'tsd', 'nucleotide_taxon',
              'nucleotide_relation', 'taxonomic_distance', 'confidence', 'call']
    base_score, base_call, _n, _e = regions_module.score_region(
        None, 'high', 3.0, None, '', '', tsd=False)
    row = ['ctg1', '100', '5000', '4901', 'composition', '1', '', '', 'Enterobacteriaceae',
           'high', '3.0', '', '', '', '', '', '', str(base_score), base_call]
    fr = tmp_path / 'x.foreign_regions.tsv'
    fr.write_text('\t'.join(header) + '\n' + '\t'.join(row) + '\n')

    results = [{'contig': 'ctg1', 'start': 200, 'end': 4000, 'assigned_taxon':
                'Bacillus phage SPP1', 'f_match': 0.9, 'reason': 'ok'}]
    host_tokens = {'escherichia', 'coli'}
    n = backfill_foreign_regions(str(fr), results, host_tokens)
    assert n == 1
    lines = fr.read_text().strip().splitlines()
    got = dict(zip(header, lines[1].split('\t')))
    assert got['nucleotide_taxon'] == 'Bacillus phage SPP1'
    assert got['nucleotide_relation'] == 'foreign'
    assert float(got['confidence']) > base_score   # nucleotide bonus applied


def test_backfill_leaves_unmatched_rows_untouched(tmp_path):
    from alienist.classify import backfill_foreign_regions
    header = ['contig', 'start', 'end', 'nucleotide_taxon', 'nucleotide_relation',
              'confidence', 'call']
    fr = tmp_path / 'x.foreign_regions.tsv'
    fr.write_text('\t'.join(header) + '\n' +
                  '\t'.join(['ctg1', '100', '500', '', '', '0.2', 'low']) + '\n')
    n = backfill_foreign_regions(str(fr), [{'contig': 'other', 'start': 1, 'end': 99,
                                            'assigned_taxon': 'X', 'f_match': 1.0}], set())
    assert n == 0
    assert 'X' not in fr.read_text()


# ---- backfill robustness ---------------------------------------------------

_FR_HEADER = ['contig', 'start', 'end', 'length', 'evidence_types', 'n_evidence',
              'top_donor_organism', 'top_donor_family', 'host_family', 'host_confidence',
              'gc_z', 'tetra_z', 'mobility', 'tsd', 'nucleotide_taxon',
              'nucleotide_relation', 'taxonomic_distance', 'confidence', 'call']


def _fr_file(tmp_path, donor_org='Bacillus subtilis'):
    from alienist import regions as regions_module
    score, call, n_ev, _ = regions_module.score_region(None, 'high', 3.0, None, '', '', tsd=False)
    row = ['ctg1', '100', '5000', '4901', 'composition', str(n_ev), donor_org, '',
           'Enterobacteriaceae', 'high', '3.0', '', '', '', '', '', '', str(score), call]
    p = tmp_path / 'x.foreign_regions.tsv'
    p.write_text('\t'.join(_FR_HEADER) + '\n' + '\t'.join(row) + '\n')
    return p, score, n_ev


def test_backfill_survives_a_tab_inside_a_text_column(tmp_path):
    # donor_org is a raw UniProt description; a stray tab used to reach DictWriter
    # as a None key and raise ValueError -- after sourmash had already run
    from alienist.classify import backfill_foreign_regions
    fr, _, _ = _fr_file(tmp_path, donor_org='Beta-lactamase\tAmpC family')
    results = [{'contig': 'ctg1', 'start': 200, 'end': 4000,
                'assigned_taxon': 'Bacillus phage SPP1', 'f_match': 0.9, 'reason': 'ok'}]
    n = backfill_foreign_regions(str(fr), results, {'escherichia', 'coli'})
    assert n == 1
    assert len(fr.read_text().strip().splitlines()) == 2   # header + the row, none lost


def test_backfill_updates_n_evidence_with_the_score(tmp_path):
    # the nucleotide relation adds a contributing signal, so the evidence count
    # must move with the confidence rather than staying at the pre-classify value
    import csv
    from alienist.classify import backfill_foreign_regions
    fr, base_score, base_n = _fr_file(tmp_path)
    results = [{'contig': 'ctg1', 'start': 200, 'end': 4000,
                'assigned_taxon': 'Bacillus phage SPP1', 'f_match': 0.9, 'reason': 'ok'}]
    backfill_foreign_regions(str(fr), results, {'escherichia', 'coli'})
    row = list(csv.DictReader(open(fr), delimiter='\t'))[0]
    assert float(row['confidence']) > base_score
    assert int(row['n_evidence']) == base_n + 1, 'n_evidence must count the nucleotide signal'


def test_backfill_writes_unix_line_endings(tmp_path):
    from alienist.classify import backfill_foreign_regions
    fr, _, _ = _fr_file(tmp_path)
    results = [{'contig': 'ctg1', 'start': 200, 'end': 4000,
                'assigned_taxon': 'Bacillus phage SPP1', 'f_match': 0.9, 'reason': 'ok'}]
    backfill_foreign_regions(str(fr), results, {'escherichia', 'coli'})
    assert b'\r' not in fr.read_bytes(), 'parse writes LF; classify must not rewrite as CRLF'


def test_backfill_reports_an_old_schema_file(tmp_path, caplog):
    import logging
    from alienist.classify import backfill_foreign_regions
    p = tmp_path / 'old.foreign_regions.tsv'
    p.write_text('contig\tstart\tend\tconfidence\tcall\nctg1\t1\t50\t0.2\tlow\n')
    with caplog.at_level(logging.WARNING):
        assert backfill_foreign_regions(str(p), [], set()) == 0
    assert any('nucleotide_relation' in r.message for r in caplog.records), \
        'skipping an old-schema file must say so rather than silently doing nothing'


# ---- classify.main() -------------------------------------------------------
#
# Every other test here calls the pieces directly. main() -- the ROI assembly,
# the host-token derivation, the write and the back-population wiring -- had no
# coverage at all, so a mis-wired step would surface only in a real run.

def _classify_inputs(tmp_path, with_regions=True):
    """A parse output directory of the shape classify expects."""
    base = tmp_path / 'x'
    (tmp_path / 'x.query.tsv').write_text(
        'query\tfamily\tgenus\tname\tnumBP_uniq\n'
        'ctg1\tEnterobacteriaceae\tEscherichia\tEscherichia coli\t50000\n')
    if with_regions:
        (tmp_path / 'x.ins_regions.tsv').write_text('contig\tstart\tend\nctg1\t1000\t6000\n')
    genome = tmp_path / 'g.fasta'
    genome.write_text('>ctg1\n' + 'ACGT' * 5000 + '\n')
    return str(tmp_path), str(genome), base


def test_classify_main_reports_no_regions_and_exits_zero(tmp_path, monkeypatch):
    # no ROIs at all is a legitimate outcome, not an error
    import logging
    indir, genome, _ = _classify_inputs(tmp_path, with_regions=False)
    db = tmp_path / 'db.zip'; db.write_text('x')
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    with caplog_records(logging.WARNING) as records:
        rc = classify.main(['-i', indir, '-b', 'x', '-q', genome, '--sourmash_db', str(db)])
    assert rc == 0
    assert any('No regions of interest' in r for r in records)


def test_classify_main_writes_results_and_backfills(tmp_path, monkeypatch):
    indir, genome, _ = _classify_inputs(tmp_path)
    db = tmp_path / 'db.zip'; db.write_text('x')

    # a foreign_regions file for the back-population step to update
    from alienist import regions as regions_module
    score, call, n_ev, _ = regions_module.score_region(None, 'high', 3.0, None, '', '', tsd=False)
    (tmp_path / 'x.foreign_regions.tsv').write_text(
        '\t'.join(_FR_HEADER) + '\n' +
        '\t'.join(['ctg1', '1000', '6000', '5001', 'composition', str(n_ev), '', '',
                   'Enterobacteriaceae', 'high', '3.0', '', '', '', '', '', '',
                   str(score), call]) + '\n')

    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    monkeypatch.setattr(classify, 'classify_regions',
                        lambda *a, **k: [{'contig': 'ctg1', 'start': 1000, 'end': 6000,
                                          'sources': 'ins', 'length': 5001,
                                          'assigned_taxon': 'Bacillus phage SPP1',
                                          'f_match': 0.9, 'reason': 'ok'}])
    rc = classify.main(['-i', indir, '-b', 'x', '-q', genome, '--sourmash_db', str(db)])
    assert rc == 0

    import csv
    out = list(csv.DictReader(open(tmp_path / 'x.region_taxonomy.tsv'), delimiter='\t'))
    assert out and out[0]['assigned_taxon'] == 'Bacillus phage SPP1'
    # the host is Escherichia, so a Bacillus phage is foreign to it
    assert out[0]['host_relation'] == 'foreign'

    # and the region file was back-populated and re-scored
    fr = list(csv.DictReader(open(tmp_path / 'x.foreign_regions.tsv'), delimiter='\t'))
    assert fr[0]['nucleotide_taxon'] == 'Bacillus phage SPP1'
    assert fr[0]['nucleotide_relation'] == 'foreign'
    assert float(fr[0]['confidence']) > score


def test_classify_main_errors_when_sourmash_is_missing(tmp_path, monkeypatch):
    indir, genome, _ = _classify_inputs(tmp_path)
    db = tmp_path / 'db.zip'; db.write_text('x')
    monkeypatch.setattr(classify, 'sourmash_available', lambda: False)
    assert classify.main(['-i', indir, '-b', 'x', '-q', genome,
                              '--sourmash_db', str(db)]) == 1


def test_classify_main_errors_on_a_missing_database(tmp_path, monkeypatch):
    indir, genome, _ = _classify_inputs(tmp_path)
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    assert classify.main(['-i', indir, '-b', 'x', '-q', genome,
                              '--sourmash_db', str(tmp_path / 'absent.zip')]) == 1


class caplog_records:
    """Capture messages from the classify logger (it logs, it does not print)."""

    def __init__(self, level):
        self.level = level
        self.records = []

    def __enter__(self):
        import logging
        outer = self

        class _H(logging.Handler):
            def emit(self, record):
                outer.records.append(record.getMessage())

        self.handler = _H(self.level)
        logging.getLogger('alienist.classify').addHandler(self.handler)
        return self.records

    def __exit__(self, *exc):
        import logging
        logging.getLogger('alienist.classify').removeHandler(self.handler)


# ---- pipeline audit 2026-11-01, M1/M4/M5 ------------------------------------

def _low_composition_region_dir(tmp_path):
    """A parse output whose one region is a composition-only candidate called low,
    with the summary and run_info parse writes alongside it."""
    import json
    from alienist import parse as parse_mod
    from alienist import regions as regions_module
    indir, genome, base = _classify_inputs(tmp_path)
    score, call, n_ev, _ = regions_module.score_region(None, 'high', 1.5, None, '', '', tsd=False)
    assert call == 'low'
    (tmp_path / 'x.foreign_regions.tsv').write_text(
        '\t'.join(_FR_HEADER) + '\n' +
        '\t'.join(['ctg1', '1000', '6000', '5001', 'composition', str(n_ev), '', '',
                   'Enterobacteriaceae', 'high', '1.5', '', '', '', '', '', '',
                   str(score), call]) + '\n')
    summary_rows = [{'contig': 'ctg1', 'start': 1000, 'end': 6000, 'call': call,
                     'confidence': score, 'etypes': ['composition'], 'donor': ''}]
    (tmp_path / 'x.summary.txt').write_text(
        'Alienist summary for "x"\n' + parse_mod.render_foreign_regions_section(summary_rows))
    (tmp_path / 'x.run_info.json').write_text(json.dumps(
        {'counts': {'foreign_regions': 1, 'foreign_regions_called': 0}}))
    return indir, genome


def test_classify_refreshes_the_summary_and_run_info_after_rescoring(tmp_path, monkeypatch):
    """M1: re-scoring lifted the region to medium in .foreign_regions.tsv, but the
    summary still said "0 of 1" and run_info counted 0 called regions."""
    import json
    indir, genome = _low_composition_region_dir(tmp_path)
    db = tmp_path / 'db.zip'; db.write_text('x')
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    monkeypatch.setattr(classify, 'classify_regions',
                        lambda *a, **k: [{'contig': 'ctg1', 'start': 1000, 'end': 6000,
                                          'sources': 'ins', 'length': 5001,
                                          'assigned_taxon': 'Bacillus phage SPP1',
                                          'f_match': 0.9, 'reason': 'ok'}])
    assert classify.main(['-i', indir, '-b', 'x', '-q', genome, '--sourmash_db', str(db)]) == 0
    import csv
    fr = list(csv.DictReader(open(tmp_path / 'x.foreign_regions.tsv'), delimiter='\t'))
    assert fr[0]['call'] in ('medium', 'high')
    summary = (tmp_path / 'x.summary.txt').read_text()
    assert summary.startswith('Alienist summary for "x"\n')
    assert 'Foreign regions (fused, medium+): 1 of 1' in summary, summary
    info = json.loads((tmp_path / 'x.run_info.json').read_text())
    assert info['counts']['foreign_regions_called'] == 1
    assert info['nucleotide_layer']['regions_rescored'] == 1


def test_classify_reads_a_gzipped_query(tmp_path, monkeypatch):
    """M4: screen forwards a .fasta.gz query, which classify opened as text."""
    import gzip
    indir, genome, _ = _classify_inputs(tmp_path)
    gz = tmp_path / 'g.fasta.gz'
    with gzip.open(str(gz), 'wt') as fo:
        fo.write(open(genome).read())
    db = tmp_path / 'db.zip'; db.write_text('x')
    seen = {}
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)

    def _capture(regions, query_index, *a, **k):
        seen['index'] = query_index
        return []
    monkeypatch.setattr(classify, 'classify_regions', _capture)
    assert classify.main(['-i', indir, '-b', 'x', '-q', str(gz), '--sourmash_db', str(db)]) == 0
    assert len(seen['index']['ctg1']) == 20000


def test_reverse_complement_copies_are_sketched_once():
    """M5: sourmash hashes canonical k-mers, so a copy in the opposite orientation
    has the same md5 and multigather -U still aborted the run."""
    from alienist import global_functions as gf
    element = 'ACGGTCAAGT' * 200
    genome = 'T' * 500 + element + 'G' * 500 + gf.revcomp(element) + 'C' * 500
    s2 = 500 + len(element) + 500
    regions = [('c1', 501, 500 + len(element), 'ins'), ('c1', s2 + 1, s2 + len(element), 'ins')]
    _untested, entries, _n2r, aliases = classify._regions_to_sketch(regions, {'c1': genome})
    assert len(entries) == 1
    assert aliases == {f'c1:{s2 + 1}-{s2 + len(element)}': f'c1:501-{500 + len(element)}'}


def test_a_phage_is_foreign_even_when_the_host_genus_is_unknown():
    """Audit 2026-11-01 L9: the viral rule was checked after the host, so a parse
    with no readable host name left every phage match blank."""
    assert classify.is_foreign_to_host('Escherichia phage Lambda', set()) == 'foreign'
    assert classify.is_foreign_to_host('Bacillus subtilis', set()) == ''


def test_host_tokens_ignores_later_assignments(tmp_path):
    # a low --min_donor_identity let E. coli outweigh the host through later iterations
    p = tmp_path / 'x.query.tsv'
    p.write_text('query\tname\tassignment_iteration\tnumBP_uniq\n'
                 'c1\tFrancisella tularensis\t0\t169369\n'
                 'c1\tEscherichia coli\t1\t300000\n'
                 'c2\tEscherichia coli\t1\t296618\n')
    assert classify._host_tokens(str(p)) == {'francisella'}


def test_host_tokens_without_an_iteration_column(tmp_path):
    p = tmp_path / 'x.query.tsv'
    p.write_text('query\tname\tnumBP_uniq\nc1\tFrancisella tularensis\t100\nc2\tEscherichia coli\t50\n')
    assert classify._host_tokens(str(p)) == {'francisella'}

# ---- non-host matches below the top match ----------------------------------

# Real gather rows (GTDB R226 representatives) for the example's contig 018 window
# holding the E. coli AmpC insert: the host tops the list and the insert is a smaller
# match, one hash at the database's scaled=1000.
_AMPC_WINDOW_CSV = (
    'name,filename,f_match,unique_intersect_bp\n'
    'GCF_000833475.1 Francisella tularensis subsp. tularensis,gtdb,0.003421,6000\n'
    'GCF_006874705.1 Leclercia adecarboxylata,gtdb,0.000206,1000\n')


def _matches(*rows):
    return [{'name': name, 'f_match': 0.1, 'bp': bp} for name, bp in rows]


def test_parse_matches_keeps_every_row_in_gather_order(tmp_path):
    p = tmp_path / 'g.csv'
    p.write_text(_AMPC_WINDOW_CSV)
    got = classify._parse_matches(str(p))
    assert [m['name'].split()[1] for m in got] == ['Francisella', 'Leclercia']
    assert [m['bp'] for m in got] == [6000, 1000]


def test_parse_matches_empty_csv_and_unnamed_signature(tmp_path):
    p = tmp_path / 'g.csv'
    p.write_text('')
    assert classify._parse_matches(str(p)) == []
    p.write_text('name,filename,f_match,unique_intersect_bp\n,/db/Bacillus_sp.fna,0.5,2000\n')
    assert classify._parse_matches(str(p))[0]['name'] == 'Bacillus_sp'


def test_nonhost_match_names_a_smaller_foreign_match():
    m = _matches(('GCF_1.1 Francisella tularensis', 6000), ('GCF_2.1 Leclercia adecarboxylata', 1000))
    assert classify.nonhost_match(m, {'francisella'}) == ('GCF_2.1 Leclercia adecarboxylata', 1000)


def test_nonhost_match_sums_all_foreign_matches_and_skips_host_ones():
    m = _matches(('Francisella tularensis', 15000), ('Escherichia coli', 3000),
                 ('Francisella opportunistica', 2000), ('Kluyvera intermedia', 1000))
    assert classify.nonhost_match(m, {'francisella'}) == ('Escherichia coli', 4000)


@pytest.mark.parametrize('rows, host', [
    ([('Francisella tularensis', 6000), ('Francisella opportunistica', 1000)], {'francisella'}),  # all host
    ([('Escherichia coli', 6000), ('Klebsiella sp', 1000)], {'francisella'}),   # the top is already foreign
    ([('Francisella tularensis', 6000)], {'francisella'}),                      # a single match
    ([('Francisella tularensis', 6000), ('Escherichia coli', 1000)], set()),    # host unknown
])
def test_nonhost_match_is_empty_when_there_is_nothing_to_add(rows, host):
    assert classify.nonhost_match(_matches(*rows), host) == ('', '')


def test_nonhost_match_without_matches():
    assert classify.nonhost_match(None, {'francisella'}) == ('', '')
    assert classify.nonhost_match([], {'francisella'}) == ('', '')


def test_nonhost_match_counts_a_phage_named_after_the_host():
    m = _matches(('Escherichia coli K-12', 6000), ('Escherichia phage Lambda', 2000))
    assert classify.nonhost_match(m, {'escherichia'}) == ('Escherichia phage Lambda', 2000)


def _fr_row(header, **values):
    return '\t'.join(str(values.get(c, '')) for c in header) + '\n'


def test_nonhost_match_is_recorded_and_leaves_relation_and_score_alone(tmp_path):
    from alienist import parse, regions as regions_module
    header = parse.FOREIGN_REGION_COLUMNS
    score, call, n_ev, _e = regions_module.score_region(None, 'high', 3.0, None, '', 'host', tsd=False)
    fr = tmp_path / 'x.foreign_regions.tsv'
    fr.write_text('\t'.join(header) + '\n' + _fr_row(
        header, contig='ctg1', start=100, end=5000, length=4901, evidence_types='composition',
        n_evidence=1, host_family='Francisellaceae', host_confidence='high', gc_z=3.0,
        confidence=score, call=call))
    results = [{'contig': 'ctg1', 'start': 100, 'end': 5000, 'reason': 'ok',
                'assigned_taxon': 'Francisella tularensis', 'f_match': 0.003,
                'matches': _matches(('Francisella tularensis', 6000), ('Leclercia adecarboxylata', 1000))}]
    assert classify.backfill_foreign_regions(str(fr), results, {'francisella'}) == 1
    got = list(__import__('csv').DictReader(open(fr), delimiter='\t'))[0]
    assert got['nucleotide_taxon'] == 'Francisella tularensis'
    assert got['nucleotide_relation'] == 'host'           # still the top match's relation
    assert got['nucleotide_nonhost_taxon'] == 'Leclercia adecarboxylata'
    assert got['nucleotide_nonhost_bp'] == '1000'
    assert float(got['confidence']) == score and got['call'] == call
    assert int(got['n_evidence']) == n_ev


def test_backfill_tolerates_a_file_without_the_nonhost_columns(tmp_path):
    from alienist import parse
    header = [c for c in parse.FOREIGN_REGION_COLUMNS if 'nonhost' not in c]
    fr = tmp_path / 'x.foreign_regions.tsv'
    fr.write_text('\t'.join(header) + '\n' + _fr_row(
        header, contig='ctg1', start=100, end=5000, gc_z=3.0, confidence=0.3, call='low'))
    results = [{'contig': 'ctg1', 'start': 100, 'end': 5000, 'assigned_taxon': 'Francisella tularensis',
                'f_match': 0.003, 'matches': _matches(('Francisella tularensis', 6000), ('Leclercia sp', 1000))}]
    assert classify.backfill_foreign_regions(str(fr), results, {'francisella'}) == 1
    assert fr.read_text().splitlines()[0].split('\t') == header


def test_write_results_reports_the_nonhost_columns(tmp_path):
    out = tmp_path / 'x.region_taxonomy.tsv'
    classify.write_results(
        [{'contig': 'c', 'start': 1, 'end': 9, 'length': 9, 'sources': 'comp', 'reason': 'ok',
          'assigned_taxon': 'Francisella tularensis', 'f_match': 0.003,
          'matches': _matches(('Francisella tularensis', 6000), ('Leclercia sp', 1000))},
         {'contig': 'd', 'start': 1, 'end': 9, 'length': 9, 'sources': 'comp', 'reason': 'no_match',
          'assigned_taxon': '', 'f_match': ''}],
        {'francisella'}, str(out))
    rows = list(__import__('csv').DictReader(open(out), delimiter='\t'))
    assert (rows[0]['host_relation'], rows[0]['nonhost_taxon'], rows[0]['nonhost_bp']) == ('host', 'Leclercia sp', '1000')
    assert (rows[1]['host_relation'], rows[1]['nonhost_taxon'], rows[1]['nonhost_bp']) == ('', '', '')


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_classify_reports_an_insert_in_a_mostly_host_window(tmp_path):
    # the window is 80% host, so the host is the top match and the insert comes second
    host, donor = _dna(120000, 11), _dna(80000, 12)
    window = host[20000:32000] + donor[10000:13000] + host[32000:35000]
    db = tmp_path / 'refdb.zip'
    sigs = []
    for ref, name in ((host, 'Escherichia coli HOST'), (donor, 'Bacillus subtilis DONOR')):
        fa = tmp_path / (name.split()[0] + '.fa'); fa.write_text(f'>x\n{ref}\n')
        sigs.append(str(fa) + '.sig')
        subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=31,scaled=200', str(fa),
                        '--name', name, '-o', sigs[-1]], check=True, capture_output=True)
    subprocess.run(['sourmash', 'sig', 'cat', *sigs, '-o', str(db)], check=True, capture_output=True)
    results = classify.classify_regions([('ctg1', 1, len(window), 'comp')], {'ctg1': window},
                                        str(db), scaled=200, min_len=2000)
    r = results[0]
    assert 'Escherichia' in r['assigned_taxon']
    assert classify.is_foreign_to_host(r['assigned_taxon'], {'escherichia'}) == 'host'
    taxon, bp = classify.nonhost_match(r['matches'], {'escherichia'})
    assert 'Bacillus' in taxon
    assert 1500 <= bp <= 4500          # about 3 kb, estimated from the sketch


def test_classify_main_errors_when_no_parse_output_exists(tmp_path, monkeypatch):
    # a mistyped basename used to exit 0 with a "no regions" warning
    indir, genome, _ = _classify_inputs(tmp_path)
    db = tmp_path / 'db.zip'; db.write_text('x')
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    assert classify.main(['-i', indir, '-b', 'mistyped', '-q', genome, '--sourmash_db', str(db)]) == 1


def test_no_regions_warning_does_not_name_the_deprecated_option(tmp_path, monkeypatch):
    import logging
    indir, genome, _ = _classify_inputs(tmp_path, with_regions=False)
    db = tmp_path / 'db.zip'; db.write_text('x')
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    with caplog_records(logging.WARNING) as records:
        classify.main(['-i', indir, '-b', 'x', '-q', genome, '--sourmash_db', str(db)])
    assert not any('--composition_scan' in r for r in records)


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
@pytest.mark.parametrize('db_name', ['damaged.zip', 'damaged.sig'])
def test_unreadable_database_is_reported_as_unreadable(tmp_path, db_name):
    # real sourmash: a .zip raises a traceback, a .sig reports a read error. The
    # message used to suggest a --ksize/--scaled mismatch for both.
    db = tmp_path / db_name
    db.write_bytes(b'not a sourmash database\n' * 50)
    region = ('ctg', 1, 2000, 'ins')
    rng = random.Random(3)
    seq = ''.join(rng.choice('ACGT') for _ in range(2000))
    with pytest.raises(RuntimeError) as exc:
        classify.classify_regions([region], {'ctg': seq}, [str(db)])
    message = str(exc.value)
    assert 'could not read the database' in message and db_name in message
    assert '--ksize' not in message and 'Traceback' not in message and '\x1b' not in message


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_ksize_mismatch_still_points_at_the_parameters(tmp_path):
    rng = random.Random(4)
    seq = ''.join(rng.choice('ACGT') for _ in range(5000))
    fasta = tmp_path / 'g.fasta'; fasta.write_text(f'>g\n{seq}\n')
    db = tmp_path / 'g.zip'
    subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=21,scaled=100', str(fasta), '-o', str(db)],
                   check=True, capture_output=True)
    with pytest.raises(RuntimeError, match='--ksize'):
        classify.classify_regions([('g', 1, 2000, 'ins')], {'g': seq}, [str(db)], ksize=31, scaled=100)


# ---- support needed to call a best match foreign ------------------------------

@pytest.mark.parametrize('name, bp, expected', [
    ('Bacillus subtilis', 1000, 'weak'),
    ('Bacillus subtilis', 2999, 'weak'),
    ('Bacillus subtilis', 3000, 'foreign'),
    ('Escherichia phage Lambda', 1000, 'weak'),       # a virus needs the same support
    ('Escherichia coli', 1000, 'host'),               # only a foreign match can be weak
    ('uncultured bacterium', 1000, ''),
])
def test_region_relation_needs_support_for_foreign(name, bp, expected):
    region = {'assigned_taxon': name, 'match_bp': bp}
    assert classify.region_relation(region, {'escherichia'}) == expected


@pytest.mark.parametrize('name, f_match, host, expected', [
    # any viral best match needs MIN_VIRAL_F_MATCH of the reference
    ('Escherichia phage ECO111 5-P', 0.0075, {'escherichia'}, 'weak'),
    ('Escherichia phage Lambda', 0.0499, {'escherichia'}, 'weak'),
    ('Escherichia phage Lambda', 0.05, {'escherichia'}, 'foreign'),
    ('Escherichia phage Lambda', 0.6, {'escherichia'}, 'foreign'),
    ('uncultured virus', 0.01, {'escherichia'}, 'weak'),        # no readable genus
    ('uncultured virus', 0.5, {'escherichia'}, 'foreign'),
    ('Escherichia phage Lambda', 0.01, set(), 'weak'),          # host genus unknown
    ('Escherichia phage Lambda', 0.5, set(), 'foreign'),
    # a viral name of another genus too: ECO111 5-P on Salmonella, A18a on E. coli
    ('Escherichia phage ECO111 5-P', 0.0075, {'salmonella'}, 'weak'),
    ('Campylobacter phage A18a', 0.04, {'escherichia'}, 'weak'),
    ('Bacillus phage phi29', 0.05, {'escherichia'}, 'foreign'),
    # not viral: the genus rule alone, whatever the fraction
    ('Bacillus subtilis', 0.001, {'escherichia'}, 'foreign'),
])
def test_region_relation_a_viral_match_needs_reference_coverage(name, f_match, host, expected):
    """A viral best match was always foreign. NCBI-viruses holds virus-named entries
    that look like bacterial assemblies or carry bacterial DNA (ECO111 5-P, 612 kb;
    A18a, about 170 kb); in a prophage benchmark they shared a few kb with ordinary
    chromosome, whatever genus the name carried."""
    region = {'assigned_taxon': name, 'match_bp': 5000, 'f_match': f_match}
    assert classify.region_relation(region, host) == expected


def test_region_relation_reads_f_match_from_text_and_treats_blank_as_zero():
    base = {'assigned_taxon': 'Escherichia phage Lambda', 'match_bp': 5000}
    assert classify.region_relation(dict(base, f_match='0.25'), {'escherichia'}) == 'foreign'
    assert classify.region_relation(dict(base, f_match=''), {'escherichia'}) == 'weak'
    assert classify.region_relation(base, {'escherichia'}) == 'weak'


def test_a_viral_match_covering_little_of_its_reference_gets_no_score_bonus(tmp_path):
    """The weak relation reaches .foreign_regions.tsv: the same region and match_bp,
    scored with a phage of the host genus covering 0.75% and 50% of its reference."""
    scores = {}
    for f_match, relation in ((0.0075, 'weak'), (0.5, 'foreign')):
        path = _foreign_regions_file(tmp_path)
        region = dict(_weak_region(4600), assigned_taxon='Escherichia phage ECO111 5-P',
                      f_match=f_match)
        classify.backfill_foreign_regions(str(path), [region], {'escherichia'})
        row = _read_tsv(path)[0]
        assert row['nucleotide_relation'] == relation
        scores[relation] = float(row['confidence'])
    assert scores['foreign'] > scores['weak']


def test_region_relation_minimum_can_be_lowered():
    region = {'assigned_taxon': 'Bacillus subtilis', 'match_bp': 1000}
    assert classify.region_relation(region, {'escherichia'}, min_foreign_bp=1000) == 'foreign'
    assert classify.region_relation(region, {'escherichia'}, min_foreign_bp=0) == 'foreign'


def _weak_region(bp):
    return {'contig': 'ctg1', 'start': 1000, 'end': 6000, 'sources': 'ins', 'length': 5001,
            'assigned_taxon': 'Bacillus subtilis', 'f_match': 0.01, 'match_bp': bp, 'reason': 'ok'}


def _foreign_regions_file(tmp_path):
    from alienist import parse
    path = tmp_path / 'x.foreign_regions.tsv'
    row = dict.fromkeys(parse.FOREIGN_REGION_COLUMNS, '')
    row.update(contig='ctg1', start='1000', end='6000', confidence='0.1', call='low',
               evidence_types='composition', tetra_z='2.0', gc_z='1.0')
    path.write_text('\t'.join(parse.FOREIGN_REGION_COLUMNS) + '\n'
                    + '\t'.join(row[c] for c in parse.FOREIGN_REGION_COLUMNS) + '\n')
    return path


def _read_tsv(path):
    import csv
    with open(path) as fo:
        return list(csv.DictReader(fo, delimiter='\t'))


def test_weak_match_gets_no_score_bonus(tmp_path):
    # the same region, supported by 1 kb and by 5 kb of shared sequence
    scores = {}
    for bp, relation in ((1000, 'weak'), (5000, 'foreign')):
        path = _foreign_regions_file(tmp_path)
        classify.backfill_foreign_regions(str(path), [_weak_region(bp)], {'escherichia'})
        row = _read_tsv(path)[0]
        assert row['nucleotide_taxon'] == 'Bacillus subtilis'
        assert row['nucleotide_relation'] == relation
        scores[relation] = float(row['confidence'])
    assert scores['foreign'] > scores['weak']


def test_results_report_the_shared_bases_and_relation(tmp_path):
    out = tmp_path / 'r.tsv'
    classify.write_results([_weak_region(1000)], {'escherichia'}, str(out))
    row = _read_tsv(out)[0]
    assert (row['match_bp'], row['host_relation']) == ('1000', 'weak')


def _main_with_results(tmp_path, monkeypatch, results, extra=()):
    import logging
    indir, genome, _ = _classify_inputs(tmp_path)
    db = tmp_path / 'db.zip'; db.write_text('x')
    monkeypatch.setattr(classify, 'sourmash_available', lambda: True)
    monkeypatch.setattr(classify, 'classify_regions', lambda *a, **k: results)
    with caplog_records(logging.WARNING) as records:
        rc = classify.main(['-i', indir, '-b', 'x', '-q', genome, '--sourmash_db', str(db), *extra])
    assert rc == 0
    return records, _read_tsv(tmp_path / 'x.region_taxonomy.tsv')


def test_main_warns_when_no_region_matched_the_host(tmp_path, monkeypatch):
    records, _ = _main_with_results(tmp_path, monkeypatch, [_weak_region(5000)])
    assert any('No region matched the host genus (escherichia)' in r for r in records)


def test_main_does_not_warn_when_a_region_matched_the_host(tmp_path, monkeypatch):
    host = dict(_weak_region(5000), assigned_taxon='Escherichia coli', start=9000, end=12000)
    records, _ = _main_with_results(tmp_path, monkeypatch, [_weak_region(5000), host])
    assert not any('No region matched the host genus' in r for r in records)


def test_main_forwards_the_minimum(tmp_path, monkeypatch):
    _, rows = _main_with_results(tmp_path, monkeypatch, [_weak_region(1000)],
                                 extra=('--min_foreign_bp', '500'))
    assert rows[0]['host_relation'] == 'foreign'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_real_sourmash_small_overlap_is_weak_and_large_is_foreign(tmp_path):
    # no host in the database: a window sharing 1 kb and one sharing 10 kb with the donor
    donor = _dna(80000, 21)
    fa = tmp_path / 'donor.fa'; fa.write_text(f'>x\n{donor}\n')
    db = tmp_path / 'db.zip'
    subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=31,scaled=200', str(fa),
                    '--name', 'Bacillus subtilis DONOR', '-o', str(db)], check=True, capture_output=True)
    native = _dna(30000, 22)
    small = native[:10000] + donor[1000:2000]
    large = native[10000:20000] + donor[20000:30000]
    results = classify.classify_regions(
        [('a', 1, len(small), 'comp'), ('b', 1, len(large), 'comp')], {'a': small, 'b': large},
        str(db), scaled=200, min_len=2000)
    relation = {r['contig']: classify.region_relation(r, {'escherichia'}) for r in results}
    assert relation == {'a': 'weak', 'b': 'foreign'}


# ---- candidate search before gather --------------------------------------------

def _sketch_db(tmp_path, name, seq, scaled, filename, singleton_name=True):
    fa = tmp_path / f'{filename}.fa'; fa.write_text(f'>x\n{seq}\n')
    db = tmp_path / filename
    cmd = ['sourmash', 'sketch', 'dna', '-p', f'k=31,scaled={scaled}', str(fa), '-o', str(db)]
    if name:
        cmd += ['--name', name]
    subprocess.run(cmd, check=True, capture_output=True)
    return str(db)


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_candidate_search_keeps_resolution_of_each_database(tmp_path):
    # searched together, prefetch reduces the query to scaled=1000, which misses most
    # of a short match in the scaled=50 database
    bact, phage = _dna(60000, 31), _dna(60000, 32)
    dbs = [_sketch_db(tmp_path, 'Bacillus subtilis B', bact, 1000, 'bact.zip'),
           _sketch_db(tmp_path, 'Escherichia phage P', phage, 50, 'phage.zip')]
    regions = {'a': bact[:10000], 'b': phage[:1500] + _dna(10000, 33), 'c': _dna(8000, 34)}
    results = classify.classify_regions([(k, 1, len(v), 'comp') for k, v in regions.items()],
                                        regions, dbs, scaled=50, min_len=0)
    by = {r['contig']: r for r in results}
    assert 'Bacillus' in by['a']['assigned_taxon']
    assert 'phage' in by['b']['assigned_taxon']
    assert 1000 <= by['b']['match_bp'] <= 2000
    assert by['c']['reason'] == 'no_match'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_candidate_search_matches_a_direct_gather(tmp_path):
    host, donor = _dna(120000, 41), _dna(80000, 42)
    db_host = _sketch_db(tmp_path, 'Escherichia coli H', host, 200, 'host.zip')
    db_donor = _sketch_db(tmp_path, 'Bacillus subtilis D', donor, 200, 'donor.zip')
    region = host[:12000] + donor[:4000]
    results = classify.classify_regions([('r', 1, len(region), 'comp')], {'r': region},
                                        [db_host, db_donor], scaled=200, min_len=0)
    q = tmp_path / 'q.fa'; q.write_text(f'>r\n{region}\n')
    sig = tmp_path / 'q.sig'
    subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=31,scaled=200', str(q), '-o', str(sig)],
                   check=True, capture_output=True)
    out = tmp_path / 'direct.csv'
    subprocess.run(['sourmash', 'gather', str(sig), db_host, db_donor, '--threshold-bp', '0',
                    '-o', str(out)], check=True, capture_output=True)
    direct = [(m['name'], m['bp'], m['f_match']) for m in classify._parse_matches(str(out))]
    assert direct and [(m['name'], m['bp'], m['f_match']) for m in results[0]['matches']] == direct


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_candidate_search_with_nothing_matching_any_database(tmp_path):
    db = _sketch_db(tmp_path, 'Bacillus subtilis B', _dna(60000, 51), 1000, 'bact.zip')
    seq = _dna(8000, 52)
    results = classify.classify_regions([('r', 1, len(seq), 'comp')], {'r': seq}, [db], scaled=1000, min_len=0)
    assert results[0]['reason'] == 'no_match'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
@pytest.mark.parametrize('length, query_scaled', [(150, 200), (40, 1000)])
def test_candidate_search_with_regions_too_short_to_hold_a_hash(tmp_path, length, query_scaled):
    # no hashes at the database's scale, or none even at the query's
    db = _sketch_db(tmp_path, 'Bacillus subtilis B', _dna(60000, 61), 100000, 'coarse.zip')
    seq = _dna(length, 62)
    results = classify.classify_regions([('r', 1, length, 'comp')], {'r': seq}, [db],
                                        scaled=query_scaled, min_len=0)
    assert results[0]['reason'] == 'no_match'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_unnamed_signature_keeps_the_database_name(tmp_path):
    donor = _dna(60000, 71)
    db = _sketch_db(tmp_path, None, donor, 200, 'mydb.zip')
    results = classify.classify_regions([('r', 1, 5000, 'comp')], {'r': donor[:5000]}, [db], scaled=200, min_len=0)
    assert results[0]['assigned_taxon'] == 'mydb'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_a_damaged_second_database_is_named(tmp_path):
    donor = _dna(60000, 81)
    good = _sketch_db(tmp_path, 'Bacillus subtilis B', donor, 200, 'good.zip')
    bad = tmp_path / 'bad.zip'; bad.write_bytes(b'not a database\n' * 50)
    with pytest.raises(RuntimeError, match='could not read the database .*bad.zip'):
        classify.classify_regions([('r', 1, 5000, 'comp')], {'r': donor[:5000]}, [good, str(bad)], scaled=200, min_len=0)


# ---- databases of different scaled values ---------------------------------------

def _hashes_at(seq, scaled, tmp_path):
    """Number of k=31 hashes of a sequence at a scaled value, by way of sourmash."""
    fa = tmp_path / 'piece.fa'; fa.write_text(f'>piece\n{seq}\n')
    sig = tmp_path / 'piece.sig'
    subprocess.run(['sourmash', 'sketch', 'dna', '-p', f'k=31,scaled={scaled}', str(fa), '-f', '-o', str(sig)],
                   check=True, capture_output=True)
    r = subprocess.run(['sourmash', 'sig', 'describe', str(sig)], check=True, capture_output=True, text=True)
    return int(next(line for line in r.stdout.splitlines() if 'size:' in line).split('size:')[1].split()[0])


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_databases_of_different_scaled_keep_a_match_too_small_for_the_coarser_scale(tmp_path):
    # searched together, the first match raises the working scale to 1000, where the
    # phage piece has no hash. A second coarse match leaves hashes in the query, so
    # sourmash goes on to check the phage and stops with an AssertionError. Hashes that
    # no reference matches would not do: gather discards them before it starts.
    first, second, phage = _dna(60000, 91), _dna(60000, 96), _dna(60000, 92)
    piece = next(p for p in (phage[s:s + 500] for s in range(0, 50000, 250))
                 if _hashes_at(p, 1000, tmp_path) == 0 and _hashes_at(p, 50, tmp_path) > 0)
    dbs = [_sketch_db(tmp_path, 'Bacillus subtilis B', first, 1000, 'first.zip'),
           _sketch_db(tmp_path, 'Geothrix paludis G', second, 1000, 'second.zip'),
           _sketch_db(tmp_path, 'Escherichia phage P', phage, 50, 'phage.zip')]
    region = first[:20000] + piece + second[:8000]
    results = classify.classify_regions([('r', 1, len(region), 'comp')], {'r': region},
                                        dbs, scaled=50, min_len=0)
    names = [m['name'] for m in results[0]['matches']]
    assert names == ['Bacillus subtilis B', 'Geothrix paludis G', 'Escherichia phage P']


def test_nonhost_bases_are_not_counted_twice_across_databases():
    matches = [{'name': 'Bacillus subtilis B', 'bp': 9000, 'db': 0},
               {'name': 'Escherichia coli E', 'bp': 3000, 'db': 0},
               {'name': 'Klebsiella pneumoniae K', 'bp': 1000, 'db': 0},
               {'name': 'Escherichia phage P', 'bp': 3500, 'db': 1}]
    assert classify.nonhost_match(matches, {'bacillus'}) == ('Escherichia coli E', 4000)


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_a_larger_match_in_a_later_database_is_the_best_match(tmp_path):
    host, donor = _dna(60000, 93), _dna(60000, 94)
    dbs = [_sketch_db(tmp_path, 'Escherichia coli H', host, 200, 'host.zip'),
           _sketch_db(tmp_path, 'Bacillus subtilis D', donor, 200, 'donor.zip')]
    region = host[:3000] + donor[:15000]
    results = classify.classify_regions([('r', 1, len(region), 'comp')], {'r': region},
                                        dbs, scaled=200, min_len=0)
    assert [m['name'] for m in results[0]['matches']] == ['Bacillus subtilis D', 'Escherichia coli H']


def test_rank_across_databases_uses_the_fraction_of_the_region(tmp_path, monkeypatch):
    # 5 kb holds few hashes at scaled=1000: fewer estimated bases than the phage at
    # scaled=50, but the larger fraction of the hashes at its own scale
    per_db = {'bact.zip': ('Salmonella enterica S', 3000, 0.75), 'phage.zip': ('Escherichia phage P', 3500, 0.70)}

    def fake_run(cmd, cwd=None, **kwargs):
        name, bp, fraction = per_db[os.path.basename(cmd[cmd.index('--db') + 1])]
        with open(os.path.join(cwd, 'regions.fasta.abc123.csv'), 'w') as fo:
            fo.write(f'name,f_match,unique_intersect_bp,f_unique_to_query\n{name},0.1,{bp},{fraction}\n')
        return subprocess.CompletedProcess(cmd, 0, '', '')

    monkeypatch.setattr(classify.subprocess, 'run', fake_run)
    candidates = []
    for filename in per_db:
        folder = tmp_path / filename
        folder.mkdir()
        candidates.append((filename, str(folder / filename)))
    assert [m['name'] for m in classify._gather_matches('q.sig', candidates, 31, 50)['abc123']] == [
        'Salmonella enterica S', 'Escherichia phage P']


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_virus_named_reference_too_large_for_a_phage_is_ignored(tmp_path):
    # both hold the same sequence, and the oversized one would win if it were searched
    shared, rest = _dna(5000, 101), _dna(classify.MAX_VIRAL_GENOME_BP + 50000, 102)
    fake = tmp_path / 'fake.fa'; fake.write_text(f'>Salmonella phage FAKE\n{shared}{rest}\n')
    real = tmp_path / 'real.fa'; real.write_text(f'>Escherichia phage REAL\n{shared}\n')
    db = tmp_path / 'viruses.zip'
    subprocess.run(['sourmash', 'sketch', 'dna', '-p', 'k=31,scaled=50', '--singleton', str(fake), str(real),
                    '-o', str(db)], check=True, capture_output=True)
    results = classify.classify_regions([('r', 1, 5000, 'comp')], {'r': shared}, [str(db)], scaled=50, min_len=0)
    assert results[0]['assigned_taxon'] == 'Escherichia phage REAL'


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_bacterial_reference_of_the_same_size_is_kept(tmp_path):
    seq = _dna(classify.MAX_VIRAL_GENOME_BP + 50000, 103)
    db = _sketch_db(tmp_path, 'Bacillus subtilis B', seq, 1000, 'big.zip')
    results = classify.classify_regions([('r', 1, 20000, 'comp')], {'r': seq[:20000]}, [db], scaled=1000, min_len=0)
    assert 'Bacillus' in results[0]['assigned_taxon']


@pytest.mark.skipif(not classify.sourmash_available(), reason='requires the sourmash CLI')
def test_database_holding_only_an_oversized_virus_gives_no_match(tmp_path):
    seq = _dna(classify.MAX_VIRAL_GENOME_BP + 50000, 104)
    db = _sketch_db(tmp_path, 'Listeria phage L', seq, 1000, 'only.zip')
    results = classify.classify_regions([('r', 1, 20000, 'comp')], {'r': seq[:20000]}, [db], scaled=1000, min_len=0)
    assert results[0]['reason'] == 'no_match'
