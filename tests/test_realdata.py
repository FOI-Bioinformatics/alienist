"""Authentic end-to-end validation against real Swiss-Prot (opt-in, slow).

Runs the real example_data/query.fasta (engineered Francisella genome) through the
full pipeline against a real Swiss-Prot DIAMOND database + SQLite metadata, and
asserts the documented ground truth: organism = Francisella, the AMPC E. coli
insertion on contig ...018, and the Bacillus Cry recombination conflict on
contig ...019. The synthetic suites prove the logic deterministically; this proves
it on real data.

Skipped unless opted in (it needs the large Swiss-Prot DB and an exhaustive align):
  ALIENIST_REALDATA=1 python -m pytest tests/test_realdata.py

The database directory is $ALIENIST_SWISSPROT_DIR when set, otherwise the first
of the known locations below that holds both swissprot.dmnd and swissprot.sql
(build them via `alienist build` / `alienist metadata`). Searching rather than
defaulting to one fixed path matters: a single hard-coded default silently
disabled this suite for a whole release cycle while a usable database sat in
another directory. The exhaustive alignment is cached as example_query.blast in
that directory, so reruns only re-parse.
"""

import os
import sys
import shutil
import subprocess

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_CANDIDATE_DB_DIRS = ('~/alienist_bench/db', '~/Desktop/UniProt')


def _find_swissprot_dir():
    """First directory holding both swissprot.dmnd and swissprot.sql, or the
    explicit override (returned as-is so a wrong path is reported, not hidden)."""
    override = os.environ.get('ALIENIST_SWISSPROT_DIR')
    if override:
        return os.path.expanduser(override)
    for candidate in _CANDIDATE_DB_DIRS:
        path = os.path.expanduser(candidate)
        if (os.path.exists(os.path.join(path, 'swissprot.dmnd'))
                and os.path.exists(os.path.join(path, 'swissprot.sql'))):
            return path
    return os.path.expanduser(_CANDIDATE_DB_DIRS[-1])


SP_DIR = _find_swissprot_dir()
DMND = os.path.join(SP_DIR, 'swissprot.dmnd')
SQL = os.path.join(SP_DIR, 'swissprot.sql')
QUERY = os.path.join(REPO_ROOT, 'example_data', 'query.fasta')
BLAST_CACHE = os.path.join(SP_DIR, 'example_query.blast')

_ready = (os.environ.get('ALIENIST_REALDATA') and shutil.which('diamond')
          and os.path.exists(DMND) and os.path.exists(SQL) and os.path.exists(QUERY))
pytestmark = [pytest.mark.realdata, pytest.mark.slow, pytest.mark.skipif(
    not _ready,
    reason='opt-in: set ALIENIST_REALDATA=1 and provide swissprot.dmnd/.sql (see module docstring)')]


def _read_tsv(path):
    import csv
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


@pytest.fixture(scope='module')
def parsed(tmp_path_factory):
    # exhaustive align (cached) so multiple assertions reuse one parse
    if not (os.path.exists(BLAST_CACHE) and os.path.getsize(BLAST_CACHE) > 0):
        r = subprocess.run([sys.executable, '-m', 'alienist.align', '-q', QUERY, '-d', DMND,
                            '-o', BLAST_CACHE, '--max_target_seqs', '0'],
                           cwd=REPO_ROOT, capture_output=True, text=True)
        assert r.returncode == 0, f'align failed:\n{r.stderr}'
    out = str(tmp_path_factory.mktemp('realdata'))
    cmd = [sys.executable, '-m', 'alienist.parse', '-i', BLAST_CACHE, '-s', SQL,
           '-o', out, '-b', 'query', '--query', QUERY, '--threads', '4',
           '--composition_scan']
    # optional rank-aware run when an NCBI taxdump is provided
    taxdump = os.environ.get('ALIENIST_TAXDUMP')
    if taxdump and os.path.isdir(taxdump):
        cmd += ['--taxdump', taxdump]
    r = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'parse failed:\n{r.stderr}'
    return {
        'ins': _read_tsv(os.path.join(out, 'query.ins.tsv')),
        'query': _read_tsv(os.path.join(out, 'query.query.tsv')),
        'conflicts': _read_tsv(os.path.join(out, 'query.query_conflicts.tsv')),
        'composition': _read_tsv(os.path.join(out, 'query.composition.tsv')),
        'summary': open(os.path.join(out, 'query.summary.txt')).read(),
        'taxdump': bool(taxdump and os.path.isdir(taxdump)),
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


def test_assignment_confidence_present_and_host_confident(parsed):
    # the new reference-bias columns are emitted
    assert parsed['query'], 'expected query.tsv rows'
    assert 'assignment_confidence' in parsed['query'][0]
    assert 'resolved_rank' in parsed['query'][0]
    # the genuine host (Francisella, high identity) is a confident call somewhere
    fra = [r for r in parsed['query'] if 'Francisella' in r.get('name', '')]
    assert fra, 'expected Francisella winner rows'
    assert any(r.get('assignment_confidence') == 'high' for r in fra)


def test_composition_scan_emitted(parsed):
    # the standalone scan ran and produced windows with the expected schema
    assert parsed['composition'], 'expected a non-empty composition.tsv'
    cols = set(parsed['composition'][0])
    assert {'contig', 'start', 'end', 'score', 'anomalous', 'tier'} <= cols


def test_ampc_graded_foreign_with_taxdump(parsed):
    if not parsed['taxdump']:
        import pytest
        pytest.skip('set ALIENIST_TAXDUMP to a directory with nodes.dmp/names.dmp')
    ampc = [r for r in parsed['ins'] if r['ins_name'] == 'AMPC_ECOLI'][0]
    # E. coli donor in a Francisella host: cross-family -> graded foreign
    assert ampc['foreign_call'] == 'foreign'
    assert ampc['divergence_rank'] in ('family', 'order', 'class', 'phylum', 'superkingdom')


@pytest.fixture(scope='module')
def screened(tmp_path_factory):
    out = str(tmp_path_factory.mktemp('realdata_screen'))
    cmd = [sys.executable, '-m', 'alienist.screen', '-q', QUERY, '-d', DMND, '-s', SQL,
           '-o', out, '-b', 'query', '--parse_threads', '4']
    r = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, f'screen failed:\n{r.stderr}'
    return {'query': _read_tsv(os.path.join(out, 'query.query.tsv')),
            'regions': _read_tsv(os.path.join(out, 'query.foreign_regions.tsv')),
            'ins': _read_tsv(os.path.join(out, 'query.ins.tsv'))}


def test_screen_keeps_francisella_as_the_host_of_contig_019(screened):
    """With a flat fast-pass cap of 25 targets per 50 kb tile the Swiss-Prot Cry
    toxins crowded Francisella out of contig 019: Bacillus became its host and
    the whole 150 kb contig was flagged as a foreign contaminant contig."""
    rows = [r for r in screened['query'] if r['query'] == 'NZ_JACVMB010000019.1']
    by_family = {}
    for r in rows:
        by_family[r['family']] = by_family.get(r['family'], 0) + int(r['numBP_uniq'])
    assert max(by_family, key=by_family.get) == 'Francisellaceae', by_family
    assert not any('foreign_contig' in r['evidence_types'] for r in screened['regions']
                   if r['contig'] == 'NZ_JACVMB010000019.1'), 'contig 019 flagged as a foreign contig'


def test_screen_finds_the_ampc_insertion(screened):
    assert any(r['ins_name'] == 'AMPC_ECOLI' and r['foreign_insertion'] == 'True'
               for r in screened['ins'])
