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


# ---- audit 2026-10-12, step 8: the paths that were never exercised ---------

class _FlakyHandler(_RangeHandler):
    """Fails the first N requests with a 503, then behaves like _RangeHandler."""
    failures_left = 2

    def do_GET(self):
        if type(self).failures_left > 0:
            type(self).failures_left -= 1
            self.send_response(503)
            self.end_headers()
            return
        super().do_GET()


class _NoRangeHandler(_RangeHandler):
    """Ignores Range and always answers 200 with the whole payload."""

    def do_GET(self):
        self.send_response(200)
        self.send_header('Content-Length', str(len(self.payload)))
        self.end_headers()
        self.wfile.write(self.payload)


class _ShortHandler(_RangeHandler):
    """Announces the full length but sends only half of it."""

    def do_GET(self):
        self.send_response(200)
        self.send_header('Content-Length', str(len(self.payload)))
        self.end_headers()
        self.wfile.write(self.payload[: len(self.payload) // 2])


def _serve(handler):
    httpd = HTTPServer(('localhost', 0), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd, f'http://localhost:{httpd.server_address[1]}/data.bin'


def test_urllib_download_retries_transient_failures(tmp_path, monkeypatch):
    monkeypatch.setattr(dl.time, 'sleep', lambda s: None)   # no real backoff in tests
    _FlakyHandler.failures_left = 2
    httpd, url = _serve(_FlakyHandler)
    try:
        part = str(tmp_path / 'data.bin.part')
        dl._urllib_download(url, part, retries=5)
        assert open(part, 'rb').read() == PAYLOAD
    finally:
        httpd.shutdown(); httpd.server_close()


def test_urllib_download_gives_up_after_the_retry_budget(tmp_path, monkeypatch):
    monkeypatch.setattr(dl.time, 'sleep', lambda s: None)
    _FlakyHandler.failures_left = 99
    httpd, url = _serve(_FlakyHandler)
    try:
        with pytest.raises(IOError, match='after 2 attempts'):
            dl._urllib_download(url, str(tmp_path / 'p'), retries=2)
    finally:
        httpd.shutdown(); httpd.server_close()


def test_urllib_download_restarts_when_the_server_ignores_range(tmp_path):
    # a 200 to a Range request means the server sent the whole file: the partial
    # content must be overwritten, not appended to
    httpd, url = _serve(_NoRangeHandler)
    try:
        part = str(tmp_path / 'data.bin.part')
        with open(part, 'wb') as fo:
            fo.write(b'GARBAGE' * 100)
        dl._urllib_download(url, part)
        assert open(part, 'rb').read() == PAYLOAD
    finally:
        httpd.shutdown(); httpd.server_close()


def test_urllib_download_rejects_a_truncated_transfer(tmp_path, monkeypatch):
    monkeypatch.setattr(dl.time, 'sleep', lambda s: None)
    httpd, url = _serve(_ShortHandler)
    try:
        with pytest.raises(IOError, match='incomplete download'):
            dl._urllib_download(url, str(tmp_path / 'p'), retries=1)
    finally:
        httpd.shutdown(); httpd.server_close()


def test_download_file_force_refetches_and_discards_a_stale_part(server, tmp_path, monkeypatch):
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: None)
    dest = tmp_path / 'data.bin'
    dest.write_bytes(b'old')
    (tmp_path / 'data.bin.part').write_bytes(b'stale partial')
    dl._download_file(server, str(dest), force=True)
    assert dest.read_bytes() == PAYLOAD and not (tmp_path / 'data.bin.part').exists()


def test_download_file_external_downloader_failure_is_an_error(tmp_path, monkeypatch):
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: ['false'])
    with pytest.raises(IOError, match='false failed'):
        dl._download_file('http://unused.invalid/x', str(tmp_path / 'x'))


def test_existing_file_is_redownloaded_when_it_disagrees_with_its_provenance(server, tmp_path, monkeypatch, caplog):
    # a complete download that was later truncated used to be skipped as
    # "already present"; its own provenance sidecar knows the size it had
    import logging
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: None)
    dest = tmp_path / 'data.bin'
    dl._download_file(server, str(dest))
    dest.write_bytes(PAYLOAD[:100])     # truncate after the fact
    with caplog.at_level(logging.WARNING):
        dl._download_file(server, str(dest))
    assert dest.read_bytes() == PAYLOAD
    assert any('changed after it was saved' in r.message for r in caplog.records)


def test_existing_file_without_provenance_is_still_skipped(tmp_path):
    dest = tmp_path / 'data.bin'
    dest.write_bytes(b'existing')
    assert dl._existing_is_trustworthy(str(dest)) == (True, None)


def test_expected_checksum_mismatch_is_an_error_and_leaves_no_file(server, tmp_path, monkeypatch):
    import hashlib
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: None)
    dest = tmp_path / 'data.bin'
    with pytest.raises(IOError, match='checksum mismatch'):
        dl._download_file(server, str(dest), expected_sha256='0' * 64)
    assert not dest.exists()
    good = hashlib.sha256(PAYLOAD).hexdigest()
    dl._download_file(server, str(dest), expected_sha256=good.upper())
    assert dest.read_bytes() == PAYLOAD


def test_extract_taxdump_flattens_paths_and_keeps_only_the_taxonomy_files(tmp_path):
    import io, tarfile
    tb = tmp_path / 'taxdump.tar.gz'
    with tarfile.open(tb, 'w:gz') as tf:
        for name, data in (('nodes.dmp', b'1\t|\t1\t|\tno rank\t|\n'),
                           ('sub/dir/names.dmp', b'1\t|\troot\t|\t\t|\tscientific name\t|\n'),
                           ('merged.dmp', b'9\t|\t1\t|\n'),
                           ('../evil.dmp', b'x'), ('readme.txt', b'x')):
            info = tarfile.TarInfo(name); info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
    dest = dl._extract_taxdump(str(tb), str(tmp_path))
    assert sorted(os.listdir(dest)) == ['merged.dmp', 'names.dmp', 'nodes.dmp']
    assert not (tmp_path.parent / 'evil.dmp').exists()


def test_build_dataset_dispatches_each_kind(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(dl, '_run_module', lambda m, a: (calls.append((m, list(a))), 0)[1])
    monkeypatch.setattr(dl, '_extract_taxdump', lambda tb, out: str(tmp_path / 'taxdump'))
    out = str(tmp_path)
    # uniprot: build + metadata
    rc = dl._build_dataset('swissprot', dl.DATASETS['swissprot'], out,
                           [f'{out}/uniprot_sprot.fasta.gz', f'{out}/uniprot_sprot.dat.gz'], None, 4)
    assert rc == 0 and [m for m, _ in calls] == ['build', 'metadata']
    assert '--threads' in calls[0][1] and calls[0][1][calls[0][1].index('--threads') + 1] == '4'
    assert calls[1][1][calls[1][1].index('-o') + 1].endswith('swissprot.sql')
    # uniref with an explicit taxdump
    calls.clear()
    rc = dl._build_dataset('uniref90', dl.DATASETS['uniref90'], out, [f'{out}/uniref90.fasta.gz'], '/tax', None)
    # audit 2026-11-01 L11: the .dmnd the docs promise for screen's --fast_database
    assert rc == 0 and [m for m, _ in calls] == ['build', 'uniref_metadata'], calls
    assert calls[0][1][calls[0][1].index('-o') + 1].endswith('uniref90.dmnd')
    assert '/tax' in calls[1][1]
    # taxdump and sourmash kinds need no submodule
    calls.clear()
    assert dl._build_dataset('taxdump', dl.DATASETS['taxdump'], out, [f'{out}/taxdump.tar.gz'], None, None) == 0
    assert dl._build_dataset('gtdb', dl.DATASETS['gtdb'], out, [f'{out}/x.zip'], None, None) == 0
    assert calls == []
    # a failing build step propagates its code
    monkeypatch.setattr(dl, '_run_module', lambda m, a: 3)
    assert dl._build_dataset('swissprot', dl.DATASETS['swissprot'], out, [f'{out}/a.fasta.gz'], None, None) == 3


def test_build_dataset_uniref_fetches_a_taxdump_when_none_is_given(tmp_path, monkeypatch):
    fetched = []
    monkeypatch.setattr(dl, '_download_file', lambda url, dest, **k: (fetched.append(url), dest)[1])
    monkeypatch.setattr(dl, '_extract_taxdump', lambda tb, out: str(tmp_path / 'taxdump'))
    monkeypatch.setattr(dl, '_run_module', lambda m, a: 0)
    assert dl._build_dataset('uniref50', dl.DATASETS['uniref50'], str(tmp_path), ['u.fasta.gz'], None, None) == 0
    assert fetched == [dl._TAXDUMP_URL]


def test_main_downloads_every_file_then_builds_and_hints(tmp_path, monkeypatch, caplog):
    import logging
    got = []

    def fake_download(url, dest, force=False, expected_sha256=None):
        got.append((url, os.path.basename(dest), force)); open(dest, 'w').close(); return dest
    monkeypatch.setattr(dl, '_download_file', fake_download)
    built = []
    monkeypatch.setattr(dl, '_build_dataset', lambda *a, **k: (built.append(a[0]), 0)[1])
    with caplog.at_level(logging.INFO):
        rc = dl.main(['swissprot', '-o', str(tmp_path / 'db'), '--build', '--force'])
    assert rc == 0
    assert [name for _u, name, _f in got] == ['uniprot_sprot.fasta.gz', 'uniprot_sprot.dat.gz']
    assert all(f for _u, _n, f in got), '--force reaches every file'
    assert built == ['swissprot']
    assert any('Next: alienist align' in r.message for r in caplog.records)


def test_main_reports_a_failed_download_and_stops(tmp_path, monkeypatch):
    def failing(url, dest, **k):
        raise IOError('simulated network failure')
    monkeypatch.setattr(dl, '_download_file', failing)
    monkeypatch.setattr(dl, '_build_dataset', lambda *a, **k: pytest.fail('build must not run'))
    assert dl.main(['taxdump', '-o', str(tmp_path), '--build']) == 1


def test_main_propagates_a_failed_build(tmp_path, monkeypatch):
    monkeypatch.setattr(dl, '_download_file', lambda url, dest, **k: (open(dest, 'w').close(), dest)[1])
    monkeypatch.setattr(dl, '_build_dataset', lambda *a, **k: 2)
    assert dl.main(['taxdump', '-o', str(tmp_path), '--build']) == 2


def test_next_step_hint_covers_every_build_kind(tmp_path, caplog):
    import logging
    with caplog.at_level(logging.INFO):
        for name in dl.DATASETS:
            dl._next_step_hint(name, dl.DATASETS[name], str(tmp_path), built=False)
            dl._next_step_hint(name, dl.DATASETS[name], str(tmp_path), built=True)
    text = '\n'.join(r.message for r in caplog.records)
    assert 'alienist build' in text and 'alienist parse' in text
    assert 'uniref_metadata' in text and 'metadata_format tsv' in text and 'classify' in text
    assert '--fast_metadata' in text


# ---- audit 2026-10-28, B1/B2: resume validation and sticky partials --------

class _VersionedHandler(_RangeHandler):
    """A server whose file can change between runs (a rolling UniProt release):
    answers HEAD with Content-Length/ETag/Last-Modified, honours If-Range, and
    returns 416 for a range at or past the end like a real server."""
    payload = PAYLOAD
    etag = '"v1"'
    last_modified = 'Mon, 01 Jan 2024 00:00:00 GMT'

    def _identity_headers(self):
        self.send_header('Content-Length', str(len(self.payload)))
        self.send_header('ETag', self.etag)
        self.send_header('Last-Modified', self.last_modified)

    def do_HEAD(self):
        self.send_response(200)
        self._identity_headers()
        self.end_headers()

    def do_GET(self):
        data = self.payload
        rng = self.headers.get('Range')
        if_range = self.headers.get('If-Range')
        if rng and rng.startswith('bytes=') and (if_range is None or if_range == self.etag):
            start = int(rng.split('=', 1)[1].split('-')[0])
            if start >= len(data):
                self.send_response(416)
                self.send_header('Content-Range', f'bytes */{len(data)}')
                self.end_headers()
                return
            chunk = data[start:]
            self.send_response(206)
            self.send_header('Content-Range', f'bytes {start}-{len(data) - 1}/{len(data)}')
            self.send_header('Content-Length', str(len(chunk)))
            self.end_headers()
            self.wfile.write(chunk)
        else:
            self.send_response(200)
            self._identity_headers()
            self.end_headers()
            self.wfile.write(data)


NEW_PAYLOAD = b'next-release-content-' * 600   # 12600 bytes, a different file


@pytest.fixture
def versioned():
    _VersionedHandler.payload = PAYLOAD
    _VersionedHandler.etag = '"v1"'
    _VersionedHandler.last_modified = 'Mon, 01 Jan 2024 00:00:00 GMT'
    httpd, url = _serve(_VersionedHandler)
    yield url
    httpd.shutdown(); httpd.server_close()


def _stdlib_only(monkeypatch):
    monkeypatch.setattr(dl, '_external_downloader_cmd', lambda url, part: None)


def _publish_new_release():
    _VersionedHandler.payload = NEW_PAYLOAD
    _VersionedHandler.etag = '"v2"'
    _VersionedHandler.last_modified = 'Tue, 02 Jan 2024 00:00:00 GMT'


def test_resume_is_restarted_when_the_upstream_file_changed(versioned, tmp_path, monkeypatch, caplog):
    """A partial from release N must not be continued with the bytes of release
    N+1: the old code appended them (the server answers 206 regardless) and the
    size check passed, so a corrupt file of exactly the right size was saved."""
    import logging
    _stdlib_only(monkeypatch)
    dest = tmp_path / 'data.bin'
    part = tmp_path / 'data.bin.part'
    # a transfer of release 1 that stopped after 4000 bytes, with its record
    dl._write_part_meta(str(part), versioned, dl._remote_identity(versioned))
    part.write_bytes(PAYLOAD[:4000])
    _publish_new_release()
    with caplog.at_level(logging.WARNING):
        dl._download_file(versioned, str(dest))
    assert dest.read_bytes() == NEW_PAYLOAD
    assert any('upstream file changed' in r.message for r in caplog.records)
    assert not part.exists() and not os.path.exists(str(part) + '.json')


def test_resume_continues_an_unchanged_upstream_file(versioned, tmp_path, monkeypatch):
    _stdlib_only(monkeypatch)
    dest = tmp_path / 'data.bin'
    part = tmp_path / 'data.bin.part'
    dl._write_part_meta(str(part), versioned, dl._remote_identity(versioned))
    part.write_bytes(PAYLOAD[:4000])
    dl._download_file(versioned, str(dest))
    assert dest.read_bytes() == PAYLOAD


def test_if_range_makes_the_server_refuse_a_stale_append(versioned, tmp_path):
    """Even without the HEAD validation, the urllib path sends If-Range with the
    recorded ETag; a changed file comes back as a full 200 and is restarted."""
    part = tmp_path / 'data.bin.part'
    part.write_bytes(PAYLOAD[:4000])
    _publish_new_release()
    dl._urllib_download(versioned, str(part), if_range='"v1"')
    assert part.read_bytes() == NEW_PAYLOAD


def test_partial_without_a_record_is_not_trusted(versioned, tmp_path, monkeypatch, caplog):
    import logging
    _stdlib_only(monkeypatch)
    dest = tmp_path / 'data.bin'
    (tmp_path / 'data.bin.part').write_bytes(b'from an older alienist, origin unknown')
    with caplog.at_level(logging.WARNING):
        dl._download_file(versioned, str(dest))
    assert dest.read_bytes() == PAYLOAD
    assert any('no record of the upstream file' in r.message for r in caplog.records)


def test_a_complete_partial_is_verified_and_renamed_not_416(versioned, tmp_path, monkeypatch):
    """A kill between the end of the transfer and the rename left a complete
    .part; the next run asked for bytes=<size>- and got 416 five times, then
    failed, on every run until the file was deleted by hand."""
    _stdlib_only(monkeypatch)
    monkeypatch.setattr(dl.time, 'sleep', lambda s: None)
    dest = tmp_path / 'data.bin'
    part = tmp_path / 'data.bin.part'
    dl._write_part_meta(str(part), versioned, dl._remote_identity(versioned))
    part.write_bytes(PAYLOAD)
    dl._download_file(versioned, str(dest))
    assert dest.read_bytes() == PAYLOAD and not part.exists()


def test_urllib_restarts_on_416(versioned, tmp_path, monkeypatch):
    monkeypatch.setattr(dl.time, 'sleep', lambda s: None)
    part = tmp_path / 'data.bin.part'
    part.write_bytes(b'x' * (len(PAYLOAD) + 10))     # past the end of the upstream file
    dl._urllib_download(versioned, str(part))
    assert part.read_bytes() == PAYLOAD


def test_checksum_mismatch_removes_the_partial(versioned, tmp_path, monkeypatch):
    """The bad .part used to stay, so every later run resumed it (416) or
    re-hashed the same bytes and failed again; only --force escaped."""
    _stdlib_only(monkeypatch)
    dest = tmp_path / 'data.bin'
    with pytest.raises(IOError, match='checksum mismatch'):
        dl._download_file(versioned, str(dest), expected_sha256='0' * 64)
    assert not (tmp_path / 'data.bin.part').exists()
    assert not (tmp_path / 'data.bin.part.json').exists()


def test_download_records_the_upstream_identity(versioned, tmp_path, monkeypatch):
    import json
    _stdlib_only(monkeypatch)
    dest = tmp_path / 'data.bin'
    dl._download_file(versioned, str(dest))
    info = json.load(open(str(dest) + '.provenance.json'))
    assert info['etag'] == '"v1"' and info['last_modified'].startswith('Mon')


def test_part_is_resumable_rules(tmp_path):
    part = tmp_path / 'x.part'
    part.write_bytes(b'12345')
    url = 'http://h/x'
    assert dl._part_is_resumable(str(part), url, None)[0] is False      # no record
    dl._write_part_meta(str(part), url, {'size': 10, 'etag': 'a', 'last_modified': None})
    assert dl._part_is_resumable(str(part), url, None) == (True, None, False)   # cannot validate
    assert dl._part_is_resumable(str(part), url, {'size': 10, 'etag': 'a'}) == (True, None, False)
    assert dl._part_is_resumable(str(part), url, {'size': 5, 'etag': 'a'})[2] is False  # size changed
    assert dl._part_is_resumable(str(part), url, {'size': 10, 'etag': 'b'})[0] is False
    assert dl._part_is_resumable(str(part), 'http://h/y', None)[0] is False
    dl._write_part_meta(str(part), url, {'size': 5, 'etag': 'a'})
    assert dl._part_is_resumable(str(part), url, {'size': 5, 'etag': 'a'}) == (True, None, True)
    part.write_bytes(b'123456')
    assert 'larger' in dl._part_is_resumable(str(part), url, {'size': 5, 'etag': 'a'})[1]


def test_a_record_without_upstream_identity_is_not_resumed(tmp_path):
    """Audit 2026-11-01 L3: when the HEAD request failed at the start, the
    record held only the URL, and a later resume against a new release passed
    validation without If-Range."""
    part = tmp_path / 'x.part'
    part.write_bytes(b'12345')
    dl._write_part_meta(str(part), 'http://h/x', None)
    ok, reason, _ = dl._part_is_resumable(str(part), 'http://h/x', {'size': 10, 'etag': 'b'})
    assert not ok and 'no upstream identity' in reason
    # and with no way to check now either, it is still resumed (If-Range is best effort)
    assert dl._part_is_resumable(str(part), 'http://h/x', None)[0]


def test_build_is_rerunnable_and_skips_up_to_date_steps(tmp_path, monkeypatch):
    """Audit 2026-11-01 L8: a second `download --build` rebuilt DIAMOND, then
    `metadata` refused the existing .sql and the run failed."""
    import os, time
    calls = []
    monkeypatch.setattr(dl, '_run_module', lambda m, a: (calls.append(m), 0)[1])
    out = str(tmp_path)
    fasta, dat = f'{out}/uniprot_sprot.fasta.gz', f'{out}/uniprot_sprot.dat.gz'
    for p in (fasta, dat):
        open(p, 'w').write('x')
    old = time.time() - 100
    os.utime(fasta, (old, old)); os.utime(dat, (old, old))
    for p in (f'{out}/swissprot.dmnd', f'{out}/swissprot.sql'):
        open(p, 'w').write('built')
    assert dl._build_dataset('swissprot', dl.DATASETS['swissprot'], out, [fasta, dat], None, None) == 0
    assert calls == []
    # --force rebuilds, removing the .sql metadata would otherwise refuse
    assert dl._build_dataset('swissprot', dl.DATASETS['swissprot'], out, [fasta, dat], None, None,
                             force=True) == 0
    assert calls == ['build', 'metadata'] and not os.path.exists(f'{out}/swissprot.sql')
