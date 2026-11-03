"""The calibration benchmark builder (tests/eval/build_region_benchmark.py)."""

import csv
import io
import os
import sys
import tarfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'eval'))
import build_region_benchmark as brb  # noqa: E402


def _add(tf, name, data):
    info = tarfile.TarInfo(name)
    info.size = len(data)
    tf.addfile(info, io.BytesIO(data))


def test_islandpick_truth_skips_the_appledouble_member(tmp_path):
    """The IslandPick archive was packed on a Mac: an AppleDouble metadata file
    `._all_gis_islandpick_iv4.csv` precedes the real CSV, and taking the first
    `.csv` member read that binary file and failed with UnicodeDecodeError."""
    rows = io.StringIO()
    w = csv.writer(rows)
    w.writerow(['accession', 'start', 'end', 'prediction_method'])
    w.writerow(['NC_000913.3', '100', '900', 'Islandpick'])
    w.writerow(['NC_OTHER.1', '1', '2', 'Islandpick'])
    with tarfile.open(tmp_path / 'islandpick.csv.tar.gz', 'w:gz') as tf:
        _add(tf, '._all_gis_islandpick_iv4.csv', b'\x00\x05\x16\x07\x00\x02Mac OS X\x8a\x00')
        _add(tf, 'all_gis_islandpick_iv4.csv', rows.getvalue().encode())
    gis = brb.fetch_islandpick_truth(str(tmp_path))
    assert gis['NC_000913.3'] == [(100, 900)]
    assert gis['NC_003197.2'] == [] and 'NC_OTHER.1' not in gis
