"""Tests for the database download command (alienist/download.py).

The registry, CLI wiring, and downloader-command construction are tested
directly. The resumable download path is exercised end-to-end against a
throwaway localhost HTTP server that supports Range requests -- no external
network, so it is safe in CI.
"""

import os
import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

import pytest

from alienist import download as dl


# ---- registry + CLI --------------------------------------------------------

def test_registry_entries_are_well_formed():
    valid_build_kinds = {'uniprot', 'uniref', 'taxdump', None}
    for name, spec in dl.DATASETS.items():
        assert set(spec) >= {'description', 'files', 'build'}, name
        assert spec['files'] and all(len(f) == 2 for f in spec['files']), name
        for url, filename in spec['files']:
            assert url.startswith('http') and filename, name
        assert spec['build'] in valid_build_kinds, name


def test_list_exits_zero_and_prints_every_dataset(capsys):
    assert dl.main(['--list']) == 0
    out = capsys.readouterr().out
    for name in dl.DATASETS:
        assert name in out


def test_cli_rejects_unknown_dataset():
    with pytest.raises(SystemExit):
        dl.main(['not_a_dataset'])


def test_cli_requires_a_dataset_without_list():
    with pytest.raises(SystemExit):
        dl.main([])


# ---- downloader command construction ---------------------------------------

def test_external_downloader_prefers_curl_with_resume(monkeypatch):
    monkeypatch.setattr(dl.shutil, 'which', lambda tool: '/usr/bin/curl' if tool == 'curl' else None)
    cmd = dl._external_downloader_cmd('http://x/y.gz', '/tmp/y.gz.part')
    assert cmd[0] == 'curl' and '-C' in cmd and '-' in cmd
    assert cmd[-1] == 'http://x/y.gz' and '/tmp/y.gz.part' in cmd


def test_external_downloader_falls_back_to_wget(monkeypatch):
    monkeypatch.setattr(dl.shutil, 'which', lambda tool: '/usr/bin/wget' if tool == 'wget' else None)
    cmd = dl._external_downloader_cmd('http://x/y.gz', '/tmp/y.gz.part')
    assert cmd[0] == 'wget' and '-c' in cmd


def test_external_downloader_none_when_absent(monkeypatch):
    monkeypatch.setattr(dl.shutil, 'which', lambda tool: None)
    assert dl._external_downloader_cmd('http://x/y', '/tmp/y.part') is None


# ---- resumable download over a localhost server ----------------------------

PAYLOAD = b'ALIENIST-REFERENCE-DATA-' * 500  # 12000 deterministic bytes


class _RangeHandler(BaseHTTPRequestHandler):
    payload = PAYLOAD

    def log_message(self, *args):  # silence the test server
        pass

    def do_GET(self):
        data = self.payload
        rng = self.headers.get('Range')
        if rng and rng.startswith('bytes='):
            start = int(rng.split('=', 1)[1].split('-')[0])
            chunk = data[start:]
            self.send_response(206)
            self.send_header('Content-Range', f'bytes {start}-{len(data) - 1}/{len(data)}')
            self.send_header('Content-Length', str(len(chunk)))
            self.end_headers()
            self.wfile.write(chunk)
        else:
            self.send_response(200)
            self.send_header('Content-Length', str(len(data)))
            self.end_headers()
            self.wfile.write(data)


@pytest.fixture
def server():
    httpd = HTTPServer(('localhost', 0), _RangeHandler)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f'http://localhost:{httpd.server_address[1]}/data.bin'
    httpd.shutdown()
    httpd.server_close()   # release the listening socket; shutdown() alone leaks it


def test_urllib_download_clean(server, tmp_path):
    part = str(tmp_path / 'data.bin.part')
    dl._urllib_download(server, part)
    assert open(part, 'rb').read() == PAYLOAD


def test_urllib_download_resumes_from_partial(server, tmp_path):
    part = str(tmp_path / 'data.bin.part')
    # pre-seed a partial file: the downloader must fetch only the remainder via Range
    with open(part, 'wb') as fo:
        fo.write(PAYLOAD[:4000])
    dl._urllib_download(server, part)
    assert open(part, 'rb').read() == PAYLOAD


def test_download_file_renames_part_to_final(server, tmp_path, monkeypatch):
    # force the stdlib path so the test does not depend on curl/wget being installed
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: None)
    dest = str(tmp_path / 'data.bin')
    dl._download_file(server, dest)
    assert os.path.exists(dest) and not os.path.exists(dest + '.part')
    assert open(dest, 'rb').read() == PAYLOAD


def test_download_file_is_idempotent(tmp_path):
    # an existing destination is not re-downloaded (no server needed -> no network)
    dest = tmp_path / 'data.bin'
    dest.write_bytes(b'existing')
    assert dl._download_file('http://unused.invalid/x', str(dest)) == str(dest)
    assert dest.read_bytes() == b'existing'


def test_download_writes_provenance_sidecar(server, tmp_path, monkeypatch):
    import hashlib
    import json
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: None)
    dest = str(tmp_path / 'data.bin')
    dl._download_file(server, dest)
    sidecar = dest + '.provenance.json'
    assert os.path.exists(sidecar)
    info = json.loads(open(sidecar).read())
    assert info['url'] == server
    assert info['timestamp_utc'].endswith('Z')
    assert info['size_bytes'] == len(PAYLOAD)
    assert info['sha256'] == hashlib.sha256(PAYLOAD).hexdigest()
