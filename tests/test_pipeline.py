"""Full-pipeline integration test: build -> align -> parse -> report.

Gated on a real `diamond` binary. Builds a tiny protein database, constructs a
nucleotide "genome" containing a host gene interrupted by a foreign gene, and
runs the whole CLI chain through the `propol` dispatcher. This is the only test
that exercises `propol build` and `propol align` against real DIAMOND end to end.
"""

import os
import sys
import shutil
import subprocess

import pytest

pytestmark = pytest.mark.skipif(shutil.which('diamond') is None,
                                reason='diamond binary not available on PATH')

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_AA = 'ACDEFGHIKLMNPQRSTVWY'
_CODON = {'A': 'GCT', 'R': 'CGT', 'N': 'AAT', 'D': 'GAT', 'C': 'TGT', 'Q': 'CAA',
          'E': 'GAA', 'G': 'GGT', 'H': 'CAT', 'I': 'ATT', 'L': 'CTT', 'K': 'AAA',
          'M': 'ATG', 'F': 'TTT', 'P': 'CCT', 'S': 'TCT', 'T': 'ACT', 'W': 'TGG',
          'Y': 'TAT', 'V': 'GTT'}


def _make_protein(seed, n):
    x = seed
    out = []
    for _ in range(n):
        x = (1103515245 * x + 12345) & 0x7fffffff
        out.append(_AA[x % 20])
    return 'M' + ''.join(out)


def _back_translate(protein):
    return ''.join(_CODON[a] for a in protein)


def _propol(work, *args):
    """Run the propol dispatcher (python -m propol.propol <args>) from the repo root."""
    return subprocess.run([sys.executable, '-m', 'propol.propol', *args],
                          cwd=REPO_ROOT, capture_output=True, text=True)


def test_full_cli_pipeline(tmp_path):
    work = str(tmp_path)
    host = _make_protein(42, 219)
    foreign = _make_protein(99999, 99)

    # --- build: protein FASTA -> DIAMOND database -------------------------
    faa = os.path.join(work, 'proteins.faa')
    with open(faa, 'w') as f:
        f.write(f'>HOSTP\n{host}\n>FOREIGNP\n{foreign}\n')
    db = os.path.join(work, 'db.dmnd')
    r = _propol(work, 'build', '-i', faa, '-o', db)
    assert r.returncode == 0, f'build failed:\n{r.stderr}'
    assert os.path.exists(db) and os.path.getsize(db) > 0

    # --- construct a genome: host gene split by the foreign gene ----------
    genome = os.path.join(work, 'genome.fasta')
    contig = _back_translate(host[:110]) + _back_translate(foreign) + _back_translate(host[110:])
    with open(genome, 'w') as f:
        f.write(f'>ctg1\n{contig}\n')

    # --- align: genome vs database ---------------------------------------
    aln = os.path.join(work, 'aln.blast')
    r = _propol(work, 'align', '-q', genome, '-d', db, '-o', aln, '--sensitivity', 'more-sensitive')
    assert r.returncode == 0, f'align failed:\n{r.stderr}'
    assert os.path.getsize(aln) > 0

    # --- metadata (TSV, since UniProt .dat is not synthesised here) -------
    meta = os.path.join(work, 'meta.tsv')
    fra = 'Bacteria;Proteobacteria;Gammaproteobacteria;Thiotrichales;Francisellaceae;Francisella'
    eco = 'Bacteria;Proteobacteria;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia'
    with open(meta, 'w') as f:
        f.write('\n'.join([
            'id\ttaxonomy_id\torganism\torganism_classification\tsequence_length',
            f'HOSTP\t665\tFrancisella tularensis subsp. novicida\t{fra}\t{len(host)}',
            f'FOREIGNP\t562\tEscherichia coli K12\t{eco}\t{len(foreign)}',
        ]) + '\n')

    # --- parse: classify + detect the foreign insertion ------------------
    out = os.path.join(work, 'out')
    r = _propol(work, 'parse', '-i', aln, '-s', meta, '-o', out, '-b', 'g',
                '--metadata_format', 'tsv', '--query', genome)
    assert r.returncode == 0, f'parse failed:\n{r.stderr}'
    ins = (open(os.path.join(out, 'g.ins.tsv')).read())
    assert 'FOREIGNP' in ins, f'foreign insertion not detected end-to-end:\n{ins}'

    # --- report: HTML output ---------------------------------------------
    r = _propol(work, 'report', '-i', out, '-b', 'g')
    assert r.returncode == 0, f'report failed:\n{r.stderr}'
    report_html = os.path.join(out, 'g.report.html')
    assert os.path.exists(report_html)
    assert 'ProPol report' in open(report_html).read()
