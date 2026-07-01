"""Tests for the UniRef -> TSV metadata helper.

These need no external tools: a tiny UniRef FASTA and a minimal NCBI taxdump
(nodes.dmp / names.dmp) are built in-test, and the produced TSV is checked for
correct ids, taxids, organisms, resolved lineages, and sequence lengths.
"""

import os
import sys
import subprocess

from alienist import uniref_metadata as um

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# minimal taxonomy: two lineages under Bacteria
# 1 root -> 2 Bacteria -> {1224 Proteobacteria -> 543 Enterobacteriaceae -> 561 Escherichia -> 562 E. coli}
#                         {1239 Firmicutes    -> 186817 Bacillaceae      -> 1386 Bacillus  -> 1428 B. thuringiensis}
_NODES = [
    (1, 1, 'no rank'),
    (2, 1, 'superkingdom'),
    (1224, 2, 'phylum'),
    (543, 1224, 'family'),
    (561, 543, 'genus'),
    (562, 561, 'species'),
    (1239, 2, 'phylum'),
    (186817, 1239, 'family'),
    (1386, 186817, 'genus'),
    (1428, 1386, 'species'),
]
_NAMES = {
    1: 'root', 2: 'Bacteria', 1224: 'Proteobacteria', 543: 'Enterobacteriaceae',
    561: 'Escherichia', 562: 'Escherichia coli', 1239: 'Firmicutes',
    186817: 'Bacillaceae', 1386: 'Bacillus', 1428: 'Bacillus thuringiensis',
}


def _write_taxdump(d):
    with open(os.path.join(d, 'nodes.dmp'), 'w') as f:
        for taxid, parent, rank in _NODES:
            f.write(f'{taxid}\t|\t{parent}\t|\t{rank}\t|\n')
    with open(os.path.join(d, 'names.dmp'), 'w') as f:
        for taxid, name in _NAMES.items():
            f.write(f'{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n')
            # an extra non-scientific name that must be ignored
            f.write(f'{taxid}\t|\t{name} synonym\t|\t\t|\tsynonym\t|\n')


def _write_uniref(path):
    with open(path, 'w') as f:
        f.write('>UniRef90_TEST1 Host protein n=5 Tax=Escherichia coli TaxID=562 RepID=AAA_ECOLI\n')
        f.write('M' + 'A' * 79 + '\n')                  # length 80
        f.write('>UniRef90_TEST2 Foreign protein n=3 Tax=Bacillus thuringiensis TaxID=1428 RepID=BBB_BACTH\n')
        f.write('M' + 'C' * 39 + '\n')                  # length 40


def test_header_parser():
    meta = um.parse_uniref_header('UniRef90_P99999 Cytochrome c n=1322 Tax=Eukaryota TaxID=2759 RepID=CYC_HUMAN')
    assert meta == {'id': 'UniRef90_P99999', 'organism': 'Eukaryota', 'taxid': 2759,
                    'description': 'Cytochrome c'}


def test_header_parser_empty_taxid():
    meta = um.parse_uniref_header('UniRef50_X n=1 Tax=unclassified TaxID= RepID=Y')
    assert meta['taxid'] == 0


def test_lineage_resolution(tmp_path):
    taxdir = str(tmp_path)
    _write_taxdump(taxdir)
    parent, names = um.load_taxonomy(taxdir)
    lineage = um.lineage_for(562, parent, names)
    # root is trimmed; ordered root -> leaf, leaf included
    assert lineage == ['Bacteria', 'Proteobacteria', 'Enterobacteriaceae', 'Escherichia', 'Escherichia coli']


def test_end_to_end_tsv(tmp_path):
    work = str(tmp_path)
    taxdir = os.path.join(work, 'taxdump')
    os.makedirs(taxdir)
    _write_taxdump(taxdir)
    fasta = os.path.join(work, 'uniref.fasta')
    _write_uniref(fasta)
    out_tsv = os.path.join(work, 'meta.tsv')

    r = subprocess.run(
        [sys.executable, '-m', 'alienist.uniref_metadata', '-i', fasta, '-o', out_tsv, '--taxdump', taxdir],
        cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'failed:\n{r.stderr}'

    lines = open(out_tsv).read().strip().splitlines()
    assert lines[0].split('\t') == ['id', 'taxonomy_id', 'organism', 'organism_classification', 'sequence_length', 'protein_name']
    rows = {ln.split('\t')[0]: ln.split('\t') for ln in lines[1:]}

    t1 = rows['UniRef90_TEST1']
    assert t1[1] == '562'
    assert t1[2] == 'Escherichia coli'
    assert t1[3] == 'Bacteria;Proteobacteria;Enterobacteriaceae;Escherichia;Escherichia coli'
    assert t1[4] == '80'

    t2 = rows['UniRef90_TEST2']
    assert t2[1] == '1428'
    assert t2[3] == 'Bacteria;Firmicutes;Bacillaceae;Bacillus;Bacillus thuringiensis'
    assert t2[4] == '40'


def test_without_taxdump_degrades_to_organism(tmp_path):
    work = str(tmp_path)
    fasta = os.path.join(work, 'uniref.fasta')
    _write_uniref(fasta)
    out_tsv = os.path.join(work, 'meta.tsv')

    r = subprocess.run(
        [sys.executable, '-m', 'alienist.uniref_metadata', '-i', fasta, '-o', out_tsv],
        cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'failed:\n{r.stderr}'

    lines = open(out_tsv).read().strip().splitlines()
    rows = {ln.split('\t')[0]: ln.split('\t') for ln in lines[1:]}
    # lineage falls back to just the organism name
    assert rows['UniRef90_TEST1'][3] == 'Escherichia coli'
