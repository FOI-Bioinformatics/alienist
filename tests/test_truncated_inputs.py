"""A truncated input must fail (or warn) instead of silently producing a partial result.

Found by end-to-end testing: `build` on a truncated .gz FASTA exited 0 with a
database holding ~3% of the sequences, and `parse` accepted an alignment cut
inside its last column. No DIAMOND required.
"""

import gzip

import pytest

from alienist import build as build_mod
from alienist import global_functions as gf
import alienist.parse as parse
import _synth


# ---- gzip integrity ---------------------------------------------------------

def _write_gz(path, text):
    with gzip.open(path, 'wt') as fo:
        fo.write(text)


def test_check_gzip_complete_accepts_intact_and_plain(tmp_path):
    good = tmp_path / 'ok.fasta.gz'
    _write_gz(good, '>a\nMKV\n' * 5000)
    plain = tmp_path / 'ok.fasta'
    plain.write_text('>a\nMKV\n')
    assert gf.check_gzip_complete(str(good)) is None
    assert gf.check_gzip_complete(str(plain)) is None


def test_check_gzip_complete_reports_truncation(tmp_path):
    good = tmp_path / 'ok.fasta.gz'
    _write_gz(good, ''.join(f'>s{i}\nMKVLAAGIVGLL{i}\n' for i in range(20000)))
    cut = tmp_path / 'cut.fasta.gz'
    cut.write_bytes(good.read_bytes()[:len(good.read_bytes()) // 2])
    msg = gf.check_gzip_complete(str(cut))
    assert msg and 'truncated' in msg


def test_build_refuses_truncated_gzip(tmp_path, monkeypatch):
    good = tmp_path / 'ok.fasta.gz'
    _write_gz(good, ''.join(f'>s{i}\nMKVLAAGIVGLL{i}\n' for i in range(20000)))
    cut = tmp_path / 'cut.fasta.gz'
    cut.write_bytes(good.read_bytes()[:len(good.read_bytes()) // 2])
    called = []
    monkeypatch.setattr(build_mod.subprocess, 'run', lambda *a, **k: called.append(a))
    monkeypatch.setattr(build_mod.shutil, 'which', lambda _: '/usr/bin/diamond')
    rc = build_mod.main(['-i', str(cut), '-o', str(tmp_path / 'db.dmnd')])
    assert rc == 1
    assert not called, 'makedb must not run on a truncated archive'


# ---- DIAMOND alignment truncation -------------------------------------------

def _row(qseq='MMMM', sseq='MMMM'):
    return '\t'.join(['ctg1', 'sp|P1|HOST_X', '70.0', '4', '0', '0', '1', '12', '1', '4',
                      '1e-50', '200.0', '+', qseq, sseq])


def test_split_diamond_line_rejects_unequal_gapped_lengths():
    with pytest.raises(parse.DiamondFormatError) as exc:
        parse.split_diamond_line(_row('MMMM', 'MM'), line_number=3)
    assert 'line 3' in str(exc.value) and 'truncated' in str(exc.value)


def test_collect_subject_ids_rejects_unterminated_final_line(tmp_path):
    p = tmp_path / 'aln.blast'
    p.write_text(_row() + '\n' + _row())          # no trailing newline
    with pytest.raises(parse.DiamondFormatError) as exc:
        parse.collect_subject_ids(str(p))
    assert 'truncated' in str(exc.value)


def test_parse_diamond_hits_rejects_unterminated_final_line(tmp_path):
    p = tmp_path / 'aln.blast'
    p.write_text(_row() + '\n' + _row())
    with pytest.raises(parse.DiamondFormatError):
        parse.parse_diamond_hits(str(p), {})


def test_collect_subject_ids_reports_truncated_gzip_alignment(tmp_path):
    good = tmp_path / 'a.blast.gz'
    _write_gz(good, (_row() + '\n') * 20000)
    cut = tmp_path / 'cut.blast.gz'
    cut.write_bytes(good.read_bytes()[:len(good.read_bytes()) // 2])
    with pytest.raises(parse.DiamondFormatError) as exc:
        parse.collect_subject_ids(str(cut))
    assert 'truncated' in str(exc.value)


def test_parse_warns_on_alignment_without_rows(tmp_path, capsys):
    aln = tmp_path / 'empty.blast'
    aln.write_text('')
    meta = tmp_path / 'meta.tsv'
    _synth.write_metadata(str(meta), [])
    parse.main(['-i', str(aln), '-s', str(meta), '-o', str(tmp_path / 'o'), '-b', 't',
                '--metadata_format', 'tsv'])
    assert 'no alignments' in capsys.readouterr().out
