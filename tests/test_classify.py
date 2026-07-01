"""Tests for the nucleotide taxonomic layer (alienist/classify.py).

Pure ROI-handling functions are tested directly. The end-to-end sourmash
classification is gated on the `sourmash` CLI being installed (skipped otherwise).
"""

import os
import random
import shutil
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
    host = {'escherichia', 'coli'}
    assert classify.is_foreign_to_host('Bacillus subtilis str 168', host) == 'foreign'
    assert classify.is_foreign_to_host('Escherichia coli O157', host) == 'host'
    assert classify.is_foreign_to_host('', host) == ''
    assert classify.is_foreign_to_host('Bacillus', set()) == ''


# ---- end-to-end (needs sourmash CLI) ---------------------------------------

def _dna(n, seed):
    r = random.Random(seed)
    return ''.join(r.choice('ACGT') for _ in range(n))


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
