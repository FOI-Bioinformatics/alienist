"""Full-pipeline integration test: build -> align -> parse -> report.

Gated on a real `diamond` binary. Builds a tiny protein database, constructs a
nucleotide "genome" containing a host gene interrupted by a foreign gene, and
runs the whole CLI chain through the `alienist` dispatcher. This is the only test
that exercises `alienist build` and `alienist align` against real DIAMOND end to end.
"""

import os
import sys
import shutil
import subprocess

import pytest

pytestmark = pytest.mark.skipif(shutil.which('diamond') is None,
                                reason='diamond binary not available on PATH')

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

from _synth import make_protein as _make_protein, back_translate as _back_translate


def _alienist(work, *args):
    """Run the alienist dispatcher (python -m alienist.alienist <args>) from the repo root."""
    return subprocess.run([sys.executable, '-m', 'alienist.alienist', *args],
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
    r = _alienist(work, 'build', '-i', faa, '-o', db)
    assert r.returncode == 0, f'build failed:\n{r.stderr}'
    assert os.path.exists(db) and os.path.getsize(db) > 0

    # --- construct a genome: host gene split by the foreign gene ----------
    genome = os.path.join(work, 'genome.fasta')
    contig = _back_translate(host[:110]) + _back_translate(foreign) + _back_translate(host[110:])
    with open(genome, 'w') as f:
        f.write(f'>ctg1\n{contig}\n')

    # --- align: genome vs database ---------------------------------------
    aln = os.path.join(work, 'aln.blast')
    r = _alienist(work, 'align', '-q', genome, '-d', db, '-o', aln, '--sensitivity', 'more-sensitive')
    assert r.returncode == 0, f'align failed:\n{r.stderr}'
    assert os.path.getsize(aln) > 0
    # align writes a provenance sidecar with the DIAMOND version and command
    import json
    sidecar = aln + '.align_info.json'
    assert os.path.exists(sidecar), 'align provenance sidecar not written'
    ai = json.loads(open(sidecar).read())
    assert ai['diamond_version'] and ai['command'][0] == 'diamond'
    assert ai['query_fasta']['sha256']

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
    r = _alienist(work, 'parse', '-i', aln, '-s', meta, '-o', out, '-b', 'g',
                '--metadata_format', 'tsv', '--query', genome)
    assert r.returncode == 0, f'parse failed:\n{r.stderr}'
    ins = (open(os.path.join(out, 'g.ins.tsv')).read())
    assert 'FOREIGNP' in ins, f'foreign insertion not detected end-to-end:\n{ins}'
    # parse ingests the align sidecar so the manifest reproduces the DIAMOND step
    ri = json.loads(open(os.path.join(out, 'g.run_info.json')).read())
    assert ri['alignment_provenance'] is not None
    assert ri['alignment_provenance']['diamond_version'] == ai['diamond_version']
    assert ri['input_alignment']['sha256']

    # --- report: HTML output ---------------------------------------------
    r = _alienist(work, 'report', '-i', out, '-b', 'g')
    assert r.returncode == 0, f'report failed:\n{r.stderr}'
    report_html = os.path.join(out, 'g.report.html')
    assert os.path.exists(report_html)
    assert 'Alienist report' in open(report_html).read()
