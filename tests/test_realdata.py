"""Authentic end-to-end validation against real Swiss-Prot (opt-in, slow).

Runs the real example_data/query.fasta (engineered Francisella genome) through the
full pipeline against a real Swiss-Prot DIAMOND database + SQLite metadata, and
asserts the documented ground truth: organism = Francisella, the AMPC E. coli
insertion on contig ...018, and the Bacillus Cry recombination conflict on
contig ...019. The synthetic suites prove the logic deterministically; this proves
it on real data.

Skipped unless opted in (it needs the large Swiss-Prot DB and an exhaustive align):
  PROPOL_REALDATA=1 PROPOL_SWISSPROT_DIR=~/Desktop/UniProt python -m pytest tests/test_realdata.py

Expects in PROPOL_SWISSPROT_DIR (default ~/Desktop/UniProt): swissprot.dmnd and
swissprot.sql (build via `propol build` / `propol metadata`). The exhaustive
alignment is cached as example_query.blast there, so reruns only re-parse.
"""

import os
import sys
import shutil
import subprocess

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SP_DIR = os.path.expanduser(os.environ.get('PROPOL_SWISSPROT_DIR', '~/Desktop/UniProt'))
DMND = os.path.join(SP_DIR, 'swissprot.dmnd')
SQL = os.path.join(SP_DIR, 'swissprot.sql')
QUERY = os.path.join(REPO_ROOT, 'example_data', 'query.fasta')
BLAST_CACHE = os.path.join(SP_DIR, 'example_query.blast')

_ready = (os.environ.get('PROPOL_REALDATA') and shutil.which('diamond')
          and os.path.exists(DMND) and os.path.exists(SQL) and os.path.exists(QUERY))
pytestmark = pytest.mark.skipif(
    not _ready,
    reason='opt-in: set PROPOL_REALDATA=1 and provide swissprot.dmnd/.sql (see module docstring)')


def _read_tsv(path):
    import csv
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


@pytest.fixture(scope='module')
def parsed(tmp_path_factory):
    # exhaustive align (cached) so multiple assertions reuse one parse
    if not (os.path.exists(BLAST_CACHE) and os.path.getsize(BLAST_CACHE) > 0):
        r = subprocess.run([sys.executable, '-m', 'propol.align', '-q', QUERY, '-d', DMND,
                            '-o', BLAST_CACHE, '--max_target_seqs', '0'],
                           cwd=REPO_ROOT, capture_output=True, text=True)
        assert r.returncode == 0, f'align failed:\n{r.stderr}'
    out = str(tmp_path_factory.mktemp('realdata'))
    r = subprocess.run([sys.executable, '-m', 'propol.parse', '-i', BLAST_CACHE, '-s', SQL,
                        '-o', out, '-b', 'query', '--query', QUERY, '--threads', '4'],
                       cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'parse failed:\n{r.stderr}'
    return {
        'ins': _read_tsv(os.path.join(out, 'query.ins.tsv')),
        'conflicts': _read_tsv(os.path.join(out, 'query.query_conflicts.tsv')),
        'summary': open(os.path.join(out, 'query.summary.txt')).read(),
    }


def test_organism_is_francisella(parsed):
    assert 'Francisella tularensis' in parsed['summary']


def test_ampc_ecoli_insertion_detected(parsed):
    ampc = [r for r in parsed['ins'] if r['ins_name'] == 'AMPC_ECOLI']
    assert ampc, 'AMPC_ECOLI insertion not detected'
    row = ampc[0]
    assert row['foreign_insertion'] == 'True'
    assert row['ins_site'] == 'SECA_FRATN'
    assert row['ins_loci_name'] == 'NZ_JACVMB010000018.1'
    start = int(row['ins_loci_coordinates'].split('-')[0])
    assert 16000 <= start <= 16300, f'unexpected AMPC position: {row["ins_loci_coordinates"]}'
    assert row['ins_family'] == 'Enterobacteriaceae' and row['target_family'] == 'Francisellaceae'


def test_bacillus_recombination_conflict(parsed):
    rows = [r for r in parsed['conflicts'] if r['ctg'] == 'NZ_JACVMB010000019.1']
    assert rows, 'expected an organism conflict on contig ...019 (Cry recombination)'
    blob = rows[0]['families_numBPs_uniq'] + rows[0]['genuses_numBPs_uniq']
    assert 'Francisella' in blob and 'Bacillus' in blob, blob
