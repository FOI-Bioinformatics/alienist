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

pytestmark = [pytest.mark.diamond, pytest.mark.skipif(shutil.which('diamond') is None,
                                reason='diamond binary not available on PATH')]

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

import _synth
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
    fra = _synth.FRANCISELLA_LINEAGE
    eco = _synth.ECOLI_LINEAGE
    with open(meta, 'w') as f:
        f.write('\n'.join([
            _synth.META_HEADER,
            f'HOSTP\t665\tFrancisella tularensis subsp. novicida\t{fra}\t{len(host)}',
            f'FOREIGNP\t562\tEscherichia coli K12\t{eco}\t{len(foreign)}',
        ]) + '\n')

    # --- parse: classify + detect the foreign insertion ------------------
    out = os.path.join(work, 'out')
    r = _alienist(work, 'parse', '-i', aln, '-s', meta, '-o', out, '-b', 'g',
                '--metadata_format', 'tsv', '--query', genome)
    assert r.returncode == 0, f'parse failed:\n{r.stderr}'
    # column-scoped: the donor must be the INSERTED protein, not merely a string
    # somewhere in the file (it also appears in target/lineage columns)
    ins = _synth.read_tsv(os.path.join(out, 'g.ins.tsv'))
    assert [r['ins_name'] for r in ins] == ['FOREIGNP'], \
        f'foreign insertion not detected end-to-end: {ins}'
    assert ins[0]['foreign_insertion'] == 'True'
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

    # --- tiled align: hits remap to genome coordinates across tile boundaries -
    # The foreign gene sits at roughly nt 331-627; tile=500/overlap=200 puts the
    # 1-500 / 301-800 boundary near it. Tiling must still recover the FOREIGNP hit
    # and remap its query coordinates back to genome space (not tile-local), which
    # the overlap + remap_blast_coordinates path is responsible for.
    aln_t = os.path.join(work, 'aln_tiled.blast')
    r = _alienist(work, 'align', '-q', genome, '-d', db, '-o', aln_t,
                  '--sensitivity', 'more-sensitive', '--tile', '500', '--tile_overlap', '200')
    assert r.returncode == 0, f'tiled align failed:\n{r.stderr}'
    contig_len = len(contig)
    foreign_rows = [ln.split('\t') for ln in open(aln_t).read().splitlines()
                    if ln.split('\t')[1] == 'FOREIGNP']
    assert foreign_rows, 'FOREIGNP hit lost by tiling'
    for row in foreign_rows:
        # qseqid is the original contig, not a tile header; coords are within the genome
        assert row[0] == 'ctg1'
        qs, qe = int(row[6]), int(row[7])
        assert 1 <= min(qs, qe) and max(qs, qe) <= contig_len, \
            f'FOREIGNP query coords {qs}-{qe} not remapped to genome (contig len {contig_len})'
    # the gene straddles a tile boundary, so it is found in BOTH tiles and the
    # overlap-zone de-duplication must collapse it to a single reported locus.
    # Asserting only "at least one row survived" (as this test used to) cannot
    # distinguish a correct collapse from a double count, nor from a dedup that
    # deletes real loci.
    assert len(foreign_rows) == 1, \
        f'expected one de-duplicated FOREIGNP locus, got {len(foreign_rows)}'
    # and the surviving coordinates must still cover the real gene position
    qs, qe = int(foreign_rows[0][6]), int(foreign_rows[0][7])
    assert min(qs, qe) < 700 and max(qs, qe) > 300, \
        f'de-duplicated FOREIGNP locus {qs}-{qe} does not cover the planted gene'

    # The untiled run is the reference answer for the same genome, so compare the
    # tiled coordinates against IT rather than against hand-written bounds: a
    # remap that is off by the tile offset, or by the overlap, still satisfies a
    # loose 300..700 window but not this.
    untiled = [ln.split('\t') for ln in open(aln).read().splitlines()
               if ln.split('\t')[1] == 'FOREIGNP']
    assert untiled, 'FOREIGNP absent from the untiled reference alignment'
    ref_s = min(min(int(row[6]), int(row[7])) for row in untiled)
    ref_e = max(max(int(row[6]), int(row[7])) for row in untiled)
    # tiles are cut at fixed offsets, so a boundary-straddling hit may be trimmed
    # at one end; the tolerance covers trimming, not a mis-added tile offset (500)
    # or overlap (200)
    assert abs(min(qs, qe) - ref_s) < 100 and abs(max(qs, qe) - ref_e) < 100, \
        f'tiled FOREIGNP {min(qs, qe)}-{max(qs, qe)} disagrees with untiled {ref_s}-{ref_e}'

    # --- --tile auto: this small genome has no contig longer than a tile, so auto
    #     skips tiling and aligns whole; the foreign gene is still detected ---------
    aln_a = os.path.join(work, 'aln_auto.blast')
    r = _alienist(work, 'align', '-q', genome, '-d', db, '-o', aln_a,
                  '--sensitivity', 'more-sensitive', '--tile', 'auto')
    assert r.returncode == 0, f'auto-tile align failed:\n{r.stderr}'
    assert 'no contig exceeds a single tile' in (r.stdout + r.stderr)
    assert any(ln.split('\t')[1] == 'FOREIGNP' for ln in open(aln_a).read().splitlines())


def test_align_writes_a_gz_output_as_gzip(tmp_path):
    """Audit 2026-11-01 M3: `align -o aln.blast.gz` wrote plain text, which parse
    then failed to decompress. The provenance sidecar describes the final file."""
    import gzip, json
    work = str(tmp_path)
    db_faa = os.path.join(work, 'db.faa')
    prot = _synth.make_protein(7, 120)
    with open(db_faa, 'w') as f:
        f.write(f'>P1\n{prot}\n')
    db = os.path.join(work, 'db.dmnd')
    subprocess.run(['diamond', 'makedb', '--in', db_faa, '--db', db], check=True, capture_output=True)
    q = os.path.join(work, 'q.fasta')
    with open(q, 'w') as f:
        f.write(f'>c1\n{_synth.back_translate(prot)}\n')
    out = os.path.join(work, 'aln.blast.gz')
    r = subprocess.run([sys.executable, '-m', 'alienist.align', '-q', q, '-d', db, '-o', out,
                        '--threads', '2'], cwd=REPO_ROOT, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = gzip.open(out, 'rt').read().strip().splitlines()
    assert rows and len(rows[0].split('\t')) == 15
    from alienist import provenance
    ai = json.load(open(out + '.align_info.json'))
    assert ai['alignment_output']['sha256'] == provenance.file_provenance(out)['sha256']
