"""Unusable inputs get a one-line error (or a warning) instead of a traceback or silence.

Found by end-to-end testing: `parse -s <a FASTA>` and `parse --query <binary>` died with
raw BioPython / UnicodeDecodeError tracebacks, a truncated .dat.gz crashed `metadata`
with an EOFError, and a --query whose contig IDs do not match the alignment was
accepted without a word. No DIAMOND required.
"""

import gzip
import sqlite3

import pytest

import alienist.parse as parse
import alienist.uniprot_to_sqlite as u2s
from test_uniprot_to_sqlite import _dat_entry, ECO


def _big_dat_gz(path, n=3000):
    text = ''.join(_dat_entry(f'P{i}_ECOLI', f'P{i:05d}', 562, 'Escherichia coli', ECO, 'x')
                   for i in range(n))
    with gzip.open(path, 'wt') as fo:
        fo.write(text)


# ---- metadata that cannot be read -------------------------------------------

def test_dat_loader_reports_a_non_uniprot_file(tmp_path):
    p = tmp_path / 'not_uniprot.dat'
    p.write_text('>contig\nACGTACGT\n')
    with pytest.raises(parse.MetadataError) as exc:
        parse.load_metadata(str(p), 'uniprot_dat', {'X'})
    assert 'UniProt' in str(exc.value)


def test_dat_loader_reports_a_truncated_gzip(tmp_path):
    good = tmp_path / 'ok.dat.gz'
    _big_dat_gz(good)
    cut = tmp_path / 'cut.dat.gz'
    cut.write_bytes(good.read_bytes()[:len(good.read_bytes()) // 2])
    with pytest.raises(parse.MetadataError) as exc:
        parse.load_metadata(str(cut), 'uniprot_dat', {'P1_ECOLI'})
    assert 'truncated' in str(exc.value)


def test_sql_loader_reports_a_file_that_is_not_a_database(tmp_path):
    p = tmp_path / 'fake.sql'
    p.write_bytes(b'this is not an sqlite database' * 50)
    with pytest.raises(parse.MetadataError):
        parse.load_metadata(str(p), 'uniprot_sql', {'X'})


def test_sql_loader_reports_a_database_without_the_table(tmp_path):
    p = tmp_path / 'empty.sql'
    sqlite3.connect(p).close()
    with pytest.raises(parse.MetadataError):
        parse.load_metadata(str(p), 'uniprot_sql', {'X'})


def test_metadata_converter_reports_a_truncated_gzip(tmp_path, capsys):
    good = tmp_path / 'ok.dat.gz'
    _big_dat_gz(good)
    cut = tmp_path / 'cut.dat.gz'
    cut.write_bytes(good.read_bytes()[:len(good.read_bytes()) // 2])
    rc = u2s.main(['-i', str(cut), '-o', str(tmp_path / 'o.sql')])
    assert rc == 1
    assert 'truncated' in capsys.readouterr().out


def test_metadata_converter_reports_a_non_uniprot_file(tmp_path, capsys):
    p = tmp_path / 'fasta.dat'
    p.write_text('>contig\nACGTACGT\n')
    assert u2s.main(['-i', str(p), '-o', str(tmp_path / 'o.sql')]) == 1


# ---- query FASTA that cannot be read -----------------------------------------

def test_query_loader_reports_a_binary_file(tmp_path):
    p = tmp_path / 'blob.fa'
    p.write_bytes(b'\xff\xfe\x00\xf7>q\n' * 20)
    with pytest.raises(parse.QueryFastaError):
        parse.load_query_sequences(str(p))


def test_query_loader_reports_text_that_is_not_fasta(tmp_path):
    p = tmp_path / 'text.fa'
    p.write_text('just some text, no header\n')
    with pytest.raises(parse.QueryFastaError):
        parse.load_query_sequences(str(p))


def test_query_loader_reports_text_before_the_first_header(tmp_path):
    """Biopython 1.86 warned and skipped such text; 1.88, the minimum, rejects it."""
    p = tmp_path / 'notes.fa'
    p.write_text('assembly v2, see notes\n>c1\nACGT\n')
    with pytest.raises(parse.QueryFastaError, match='could not be read as a FASTA file'):
        parse.load_query_sequences(str(p))
    gz = tmp_path / 'text.fa.gz'
    with gzip.open(gz, 'wt') as fo:
        fo.write('just some text\n')
    with pytest.raises(parse.QueryFastaError):
        parse.load_query_sequences(str(gz))


def test_query_loader_warns_when_the_file_has_no_sequences(tmp_path, capsys):
    p = tmp_path / 'empty.fa'
    p.write_text('')
    assert parse.load_query_sequences(str(p)) == {}
    assert 'no sequences' in capsys.readouterr().out


# ---- query FASTA vs alignment contig IDs --------------------------------------

def test_query_alignment_check_is_silent_when_ids_match():
    assert parse.query_alignment_mismatch({'c1', 'c2'}, {'c1': 'A', 'c2': 'C', 'c3': 'G'}) is None


def test_query_alignment_check_names_the_unmatched_contigs():
    msg = parse.query_alignment_mismatch({'c1', 'c2', 'c9'}, {'c1': 'A', 'c2': 'C'})
    assert '1 of 3' in msg and 'c9' in msg


def test_query_alignment_check_flags_a_complete_mismatch():
    msg = parse.query_alignment_mismatch({'a', 'b'}, {'x': 'A', 'y': 'C'})
    assert 'none' in msg.lower() and '--query' in msg


def test_query_alignment_check_ignores_absent_query():
    assert parse.query_alignment_mismatch({'a'}, {}) is None
