"""Tests for the metadata pipeline: uniprot_to_sqlite (.dat -> .sql) and parse's
consumption of the resulting SQLite metadata. Previously both were untested.

No DIAMOND: the alignment is a hand-built gapped fixture (as in test_parse_engine).
"""

import sqlite3

import _synth
import alienist.uniprot_to_sqlite as u2s
import alienist.parse as parse


def _dat_entry(entry_name, acc, taxid, organism, lineage, desc, length=100):
    oc = '; '.join(lineage) + '.'
    # SwissProt flat-file record BioPython can parse
    return (
        f'ID   {entry_name:<20} Reviewed;    {length:>6} AA.\n'
        f'AC   {acc};\n'
        f'DT   01-JAN-2020, integrated into UniProtKB/Swiss-Prot.\n'
        f'DE   RecName: Full={desc};\n'
        f'OS   {organism}.\n'
        f'OC   {oc}\n'
        f'OX   NCBI_TaxID={taxid};\n'
        f'SQ   SEQUENCE   {length} AA;  11000 MW;  ABCDEF0123456789 CRC64;\n'
        '     MKTAYIAKQR QISFVKSHFS RQLEERLGLI EVQAPILSRV GDGTQDNLSG AEKAVQVKVK\n'
        '     ALPDAQFEVV HSLAKWKRQT LGQHDFSAGE GLYTHMKALR PDEDRLSPLH\n'
        '//\n'
    )


ECO = ['Bacteria', 'Proteobacteria', 'Gammaproteobacteria', 'Enterobacterales', 'Enterobacteriaceae', 'Escherichia']
BAC = ['Bacteria', 'Firmicutes', 'Bacilli', 'Bacillales', 'Bacillaceae', 'Bacillus']


def _write_dat(path):
    path.write_text(
        _dat_entry('HOSTP', 'P11111', 562, 'Escherichia coli', ECO, 'Host protein', length=80)
        + _dat_entry('FOREIGNP', 'P22222', 1428, 'Bacillus thuringiensis', BAC, 'Foreign protein', length=40)
    )


def test_dat_to_sqlite_builds_queryable_db(tmp_path):
    dat = tmp_path / 'meta.dat'
    _write_dat(dat)
    db = tmp_path / 'meta.sql'
    rc = u2s.main(['-i', str(dat), '-o', str(db)])
    assert rc == 0 and db.exists()

    conn = sqlite3.connect(str(db))
    cols = {r[1] for r in conn.execute('PRAGMA table_info(uniprot)')}
    # the columns parse's SQL path selects must be present
    assert {'entry_name', 'taxonomy_id', 'organism', 'organism_classification',
            'sequence_length'} <= cols
    rows = dict(conn.execute('SELECT entry_name, taxonomy_id FROM uniprot').fetchall())
    conn.close()
    # taxonomy_id is stored as text (from the UniProt list field); parse coerces via int()
    assert {k: int(v) for k, v in rows.items()} == {'HOSTP': 562, 'FOREIGNP': 1428}


def test_refuses_to_overwrite_existing_db(tmp_path):
    dat = tmp_path / 'meta.dat'
    _write_dat(dat)
    db = tmp_path / 'meta.sql'
    db.write_text('sentinel')          # already exists
    assert u2s.main(['-i', str(dat), '-o', str(db)]) == 1
    assert db.read_text() == 'sentinel'   # untouched


def test_parse_consumes_sqlite_metadata_end_to_end(tmp_path):
    # build the .sql from a .dat, then run parse's uniprot_sql path against it
    dat = tmp_path / 'meta.dat'
    _write_dat(dat)
    db = tmp_path / 'meta.sql'
    assert u2s.main(['-i', str(dat), '-o', str(db)]) == 0

    hq = 'M' * 40 + 'I' * 40 + 'M' * 40
    hr = 'M' * 40 + '-' * 40 + 'M' * 40
    blast = tmp_path / 'aln.blast'
    blast.write_text('\n'.join([
        # subject IDs are UniProt-style "sp|ACC|ENTRY"; parse splits to the entry name
        '\t'.join(map(str, ['ctg1', 'sp|P11111|HOSTP', 70.0, 120, 0, 1, 1, 360, 1, 80, 1e-50, 200.0, '+', hq, hr])),
        '\t'.join(map(str, ['ctg1', 'sp|P22222|FOREIGNP', 98.0, 40, 0, 0, 121, 240, 1, 40, 1e-40, 150.0, '+', 'F' * 40, 'F' * 40])),
    ]) + '\n')
    out = tmp_path / 'out'
    rc = parse.main(['-i', str(blast), '-s', str(db), '-o', str(out), '-b', 'x'])
    assert rc == 0
    # column-scoped: FOREIGNP must be the donor, not an incidental substring
    ins = _synth.read_tsv(out / 'x.ins.tsv')
    assert [r['ins_name'] for r in ins] == ['FOREIGNP'], \
        f'foreign insertion not detected via SQL metadata: {ins}'
    # and the lineage really came out of the SQLite loader, which is the point
    assert ins[0]['ins_organism'] and ins[0]['ins_lineage']


# ---- metadata.py wrapper ---------------------------------------------------

def test_metadata_wrapper_builds_sql_with_selected_keys(tmp_path):
    import sqlite3
    import alienist.metadata as metadata
    dat = tmp_path / 'meta.dat'
    _write_dat(dat)
    db = tmp_path / 'meta.sql'
    rc = metadata.main(['-i', str(dat), '-o', str(db)])
    assert rc == 0 and db.exists()
    conn = sqlite3.connect(str(db))
    cols = {r[1] for r in conn.execute('PRAGMA table_info(uniprot)')}
    conn.close()
    # the wrapper requests exactly the columns parse needs (incl. description)
    assert {'entry_name', 'taxonomy_id', 'organism', 'organism_classification',
            'sequence_length', 'description'} <= cols


def test_metadata_wrapper_missing_input_returns_nonzero(tmp_path):
    import alienist.metadata as metadata
    assert metadata.main(['-i', str(tmp_path / 'nope.dat'), '-o', str(tmp_path / 'o.sql')]) == 1


def test_an_interrupted_build_leaves_no_sql(tmp_path, monkeypatch):
    """Audit 2026-11-01 L8: the .sql was written in place, so an interrupted
    build left a partial database that parse accepted."""
    import pytest
    from alienist import uniprot_to_sqlite as u2s
    dat = tmp_path / 'm.dat'; _write_dat(dat)
    out = tmp_path / 'm.sql'
    real_parse = u2s.SwissProt.parse
    calls = {'n': 0}

    def interrupted_parse(handle):
        calls['n'] += 1
        records = real_parse(handle)
        if calls['n'] == 1:            # the schema pass
            yield from records
            return
        yield next(records)            # the row-writing pass: one row, then Ctrl-C
        raise KeyboardInterrupt
    monkeypatch.setattr(u2s.SwissProt, 'parse', interrupted_parse)
    with pytest.raises(KeyboardInterrupt):
        u2s.main(['-i', str(dat), '-o', str(out)])
    assert not out.exists()
    monkeypatch.setattr(u2s.SwissProt, 'parse', real_parse)
    assert u2s.main(['-i', str(dat), '-o', str(out)]) == 0 and out.exists()
