#!/usr/bin/env python3
"""Download (and optionally build) the reference databases Alienist uses.

Getting Alienist running otherwise means fetching UniProt files by hand and
running build/metadata yourself, and the nucleotide layer additionally needs a
GTDB / NCBI-viruses sourmash database and an NCBI taxdump. This command fetches
any of those datasets from their canonical mirrors.

By default it downloads the raw files only and prints the next command. With
--build it also produces the ready-to-use database:
  - swissprot / trembl : build the DIAMOND database (.dmnd) and, from the .dat,
    the SQLite metadata (.sql)
  - uniref90 / uniref50: build the DIAMOND database (.dmnd) and the TSV metadata
    (needs an NCBI taxdump; one is fetched automatically when --taxdump is not
    supplied)
  - taxdump            : extract nodes.dmp / names.dmp / merged.dmp
  - gtdb / ncbi-viruses: already usable sourmash databases; nothing to build

Downloads are resumable. When curl or wget is on PATH they are used (their
resume/-progress handling is the most robust for the multi-GB datasets);
otherwise a pure-Python urllib fallback resumes via HTTP Range requests. Files
are written to a ".part" sidecar and renamed only once complete, so an
interrupted download never leaves a truncated file that looks finished.

A resume is validated before it starts. The UniProt files live under a rolling
"current_release" tree, so a partial file left from one release must not be
continued with the bytes of the next (the server answers a Range request with
206 regardless, and the result is a corrupt file of exactly the expected size).
When a transfer starts, the upstream file's identity (ETag, Last-Modified, size,
URL) is recorded in "<file>.part.json"; before resuming, the upstream is HEADed
and a partial whose record disagrees -- or that has no record (an older
alienist), or is larger than the upstream -- is discarded and fetched afresh. The
urllib path additionally sends If-Range so the server itself refuses to append
to a changed file. A partial that is already complete is verified and renamed
instead of producing an HTTP 416 that no retry can clear, and a partial that
fails its checksum is removed rather than left to fail every later run.

The sourmash URLs are kept in sync with the download links in classify.py's
module docstring.
"""

import argparse
import json
import logging
import os
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request

from alienist import cli_args
from alienist import global_functions
from alienist import provenance as provenance_module

log = logging.getLogger('alienist.download')

software_description = 'Alienist download: fetch (and optionally build) the reference databases.'

# UniProt release files live under the rolling "current_release" tree; the NCBI
# taxdump and the sourmash databases are versioned. See classify.py for the
# sourmash download notes.
_UNIPROT = 'https://ftp.uniprot.org/pub/databases/uniprot/current_release'
_KB = _UNIPROT + '/knowledgebase/complete'
_UNIREF = _UNIPROT + '/uniref'
_TAXDUMP_URL = 'https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz'
_GTDB_URL = ('https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/gtdb-rs226/'
             'gtdb-reps-rs226-k31.dna.zip')
_NCBI_VIRUSES_URL = ('https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db.new/'
                     'ncbi-viruses-2025.01/ncbi-viruses-2025.01.dna.k=31.sig.zip')


# Each dataset: the files to fetch (url, local filename[, sha256]) and how to
# build it. No entry carries a checksum today: the UniProt files live under a
# rolling "current_release" path whose content changes every release, and the
# sourmash/taxdump hosts publish none alongside the files. The slot exists so a
# pinned mirror can be verified.
# build kinds: 'uniprot' (DIAMOND db + SQLite metadata), 'uniref' (DIAMOND db + TSV metadata),
# 'taxdump' (extract the tarball), or None (already usable as-is).
DATASETS = {
    'swissprot': {
        'description': 'UniProtKB/Swiss-Prot (reviewed) sequences + metadata (~0.6 GB)',
        'files': [(_KB + '/uniprot_sprot.fasta.gz', 'uniprot_sprot.fasta.gz'),
                  (_KB + '/uniprot_sprot.dat.gz', 'uniprot_sprot.dat.gz')],
        'build': 'uniprot',
    },
    'trembl': {
        'description': 'UniProtKB/TrEMBL (unreviewed) sequences + metadata (very large, ~180 GB)',
        'files': [(_KB + '/uniprot_trembl.fasta.gz', 'uniprot_trembl.fasta.gz'),
                  (_KB + '/uniprot_trembl.dat.gz', 'uniprot_trembl.dat.gz')],
        'build': 'uniprot',
    },
    'uniref90': {
        'description': 'UniRef90 clustered sequences, a ready reduced database (~50 GB)',
        'files': [(_UNIREF + '/uniref90/uniref90.fasta.gz', 'uniref90.fasta.gz')],
        'build': 'uniref',
    },
    'uniref50': {
        'description': 'UniRef50 clustered sequences, a coarser reduced database (~15 GB)',
        'files': [(_UNIREF + '/uniref50/uniref50.fasta.gz', 'uniref50.fasta.gz')],
        'build': 'uniref',
    },
    'taxdump': {
        'description': 'NCBI taxonomy dump (nodes.dmp + names.dmp + merged.dmp) for rank-aware calls (~60 MB)',
        'files': [(_TAXDUMP_URL, 'taxdump.tar.gz')],
        'build': 'taxdump',
    },
    'gtdb': {
        'description': 'GTDB R226 bacteria/archaea sourmash DB for classify (k=31; ~3.7 GB)',
        'files': [(_GTDB_URL, 'gtdb-reps-rs226-k31.dna.zip')],
        'build': None,
    },
    'ncbi-viruses': {
        'description': 'NCBI viruses 2025.01 sourmash DB for classify (phage/viral, k=31; ~1.4 GB)',
        'files': [(_NCBI_VIRUSES_URL, 'ncbi-viruses-2025.01.dna.k=31.sig.zip')],
        'build': None,
    },
}


def _run_module(module, module_args):
    """Run an Alienist submodule as a subprocess; return the return code."""
    return subprocess.run([sys.executable, '-m', 'alienist.' + module] + module_args).returncode


# ---- downloading -----------------------------------------------------------

def _human(nbytes):
    """Format a byte count as a compact human-readable string."""
    size = float(nbytes)
    for unit in ('B', 'KB', 'MB', 'GB', 'TB'):
        if size < 1024 or unit == 'TB':
            return f'{size:.1f} {unit}'
        size /= 1024


def _external_downloader_cmd(url, part):
    """Return a resumable curl/wget command writing to `part`, or None if neither
    is on PATH. curl -C - and wget -c both resume a partial download."""
    if shutil.which('curl'):
        return ['curl', '-L', '-f', '--retry', '5', '-C', '-', '-o', part, url]
    if shutil.which('wget'):
        return ['wget', '-c', '-O', part, url]
    return None


def _remote_identity(url, timeout=60):
    """HEAD `url` and return {'size', 'etag', 'last_modified'} (each None when the
    server does not say), or None when the request fails -- a server without HEAD
    support or a network error must not stop the download, only the validation."""
    req = urllib.request.Request(url, method='HEAD')
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            headers = resp.headers
            length = headers.get('Content-Length')
            return {'size': int(length) if length and length.strip().isdigit() else None,
                    'etag': headers.get('ETag'),
                    'last_modified': headers.get('Last-Modified')}
    except Exception as exc:  # noqa: BLE001 - validation is best-effort, the download is not
        log.info(f'could not query the upstream file identity ({exc}); a partial '
                 'download cannot be validated against it')
        return None


def _part_meta_path(part):
    return part + '.json'


def _write_part_meta(part, url, remote):
    """Record what upstream file a partial download belongs to."""
    info = {'url': url, 'started_utc': provenance_module.utc_timestamp()}
    info.update(remote or {})
    with global_functions.atomic_write(_part_meta_path(part)) as fo:
        json.dump(info, fo, indent=2)


def _read_part_meta(part):
    try:
        with open(_part_meta_path(part)) as fo:
            info = json.load(fo)
        return info if isinstance(info, dict) else None
    except (OSError, ValueError):
        return None


def _remove_part(part):
    for path in (part, _part_meta_path(part)):
        try:
            os.remove(path)
        except FileNotFoundError:
            pass


def _part_is_resumable(part, url, remote):
    """Whether `part` may be continued with bytes of `url`. Returns
    (ok, reason, complete): `complete` is True when the partial already holds
    the whole upstream file (nothing to transfer, only verify and rename).

    The record written when the transfer started must match the upstream now:
    same URL, same ETag / Last-Modified where both are known, same size where
    both are known. Without a record there is nothing to validate against and
    the partial is not trusted: continuing it with the bytes of a different
    release gave a corrupt file of exactly the expected size."""
    meta = _read_part_meta(part)
    if meta is None:
        return False, 'no record of the upstream file it was fetched from', False
    if meta.get('url') != url:
        return False, f"it was fetched from a different URL ({meta.get('url')})", False
    have = os.path.getsize(part)
    if remote is None:
        # cannot validate now; the urllib path still sends If-Range
        return True, None, False
    if not any(meta.get(k) for k in ('etag', 'last_modified', 'size')):
        # the HEAD request failed when the transfer started, so the record says
        # nothing about which file the bytes came from; continuing it against
        # the upstream as it is now is the corrupt-append case this guards
        return False, 'its record holds no upstream identity to check it against', False
    for key, label in (('etag', 'ETag'), ('last_modified', 'Last-Modified')):
        if meta.get(key) and remote.get(key) and meta[key] != remote[key]:
            return False, f'the upstream file changed ({label} {meta[key]} -> {remote[key]})', False
    size = remote.get('size')
    if size is not None:
        if meta.get('size') is not None and meta['size'] != size:
            return False, f"the upstream file changed (size {meta['size']} -> {size})", False
        if have > size:
            return False, f'it is larger ({have} bytes) than the upstream file ({size})', False
        if have == size:
            return True, None, True
    return True, None, False


def _urllib_download(url, part, retries=5, chunk=1 << 20, if_range=None, total_hint=None):
    """Pure-stdlib resumable download of `url` into `part`.

    Resumes from the current size of `part` via an HTTP Range request; a 206
    response is appended to, a 200 (server ignored the range) restarts from
    scratch. With `if_range` (the upstream ETag or Last-Modified recorded when
    the partial was started) the server is asked to honour the range only if
    the file is unchanged, and answers 200 otherwise -- a restart, never a
    corrupt append. A 416 (the range starts at or past the end of the file: the
    partial is complete or stale) discards the partial and restarts; with
    `total_hint` a partial of exactly that size is complete and nothing is
    requested. Retries with exponential backoff on transient errors, then
    verifies the final size against the reported total. Raises on
    unrecoverable failure."""
    last_error = None
    for attempt in range(retries):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have and total_hint is not None and have == total_hint:
            return
        req = urllib.request.Request(url)
        if have:
            req.add_header('Range', f'bytes={have}-')
            if if_range:
                req.add_header('If-Range', if_range)
        try:
            # a socket timeout so a stalled connection re-enters the retry loop
            # instead of blocking forever
            with urllib.request.urlopen(req, timeout=60) as resp:
                # total expected bytes: from Content-Range when resuming, else Content-Length
                content_range = resp.headers.get('Content-Range')
                if resp.status == 200 and have:
                    have = 0  # server ignored the range -> start over
                total = None
                if content_range and '/' in content_range:
                    tail = content_range.rsplit('/', 1)[1].strip()
                    total = int(tail) if tail.isdigit() else None
                elif resp.headers.get('Content-Length'):
                    total = have + int(resp.headers['Content-Length'])
                mode = 'ab' if have else 'wb'
                downloaded = have
                with open(part, mode) as fo:
                    while True:
                        block = resp.read(chunk)
                        if not block:
                            break
                        fo.write(block)
                        downloaded += len(block)
                        if total:
                            pct = downloaded / total * 100
                            print(f'\r  {_human(downloaded)} / {_human(total)} ({pct:.1f}%)',
                                  end='', flush=True)
                        else:
                            print(f'\r  {_human(downloaded)}', end='', flush=True)
            print()
            if total is not None and os.path.getsize(part) != total:
                raise IOError(f'incomplete download: {os.path.getsize(part)} of {total} bytes')
            return
        except urllib.error.HTTPError as e:
            if e.code == 416 and have:
                # the partial is at or past the end of the (current) upstream file:
                # complete from a stale release, or stale outright. It can never be
                # continued, so start over rather than fail every later run too.
                log.warning(f'server rejected the resume range ({have} bytes already '
                            'present); discarding the partial download and restarting')
                os.remove(part)
                last_error = e
                continue
            last_error = e
            wait = 2 ** attempt
            log.warning(f'download attempt {attempt + 1}/{retries} failed ({e}); retrying in {wait}s')
            time.sleep(wait)
        except Exception as e:  # noqa: BLE001 - retry any transient network/IO error
            last_error = e
            wait = 2 ** attempt
            log.warning(f'download attempt {attempt + 1}/{retries} failed ({e}); retrying in {wait}s')
            time.sleep(wait)
    raise IOError(f'failed to download {url} after {retries} attempts: {last_error}')


def _recorded_size(dest):
    """size_bytes from <dest>.provenance.json, or None when absent/unreadable."""
    try:
        with open(dest + '.provenance.json') as fo:
            size = json.load(fo).get('size_bytes')
        return size if isinstance(size, int) else None
    except (OSError, ValueError, AttributeError):
        return None


def _existing_is_trustworthy(dest):
    """Decide whether an already-present `dest` can be skipped. Returns (ok, reason).

    A zero-length file is never trusted. When the file's own provenance sidecar
    records a size, the two must agree: a file that is shorter than the size
    recorded when it was saved was truncated afterwards, and one that is longer
    was appended to or replaced. Without a sidecar the file is accepted as-is
    (there is nothing to check it against), which is the pre-1.8 behaviour."""
    size = os.path.getsize(dest)
    if size == 0:
        return False, 'exists but is empty'
    recorded = _recorded_size(dest)
    if recorded is not None and recorded != size:
        return False, (f'is {size} bytes but its provenance sidecar recorded {recorded}; '
                       'the file was changed after it was saved')
    return True, None


def _verify_checksum(dest, expected_sha256):
    """Raise IOError when `dest` does not hash to `expected_sha256`."""
    actual = provenance_module.sha256_file(dest)
    if actual != expected_sha256.lower():
        raise IOError(f'checksum mismatch for {dest}: expected sha256 {expected_sha256}, '
                      f'got {actual}')


def _download_file(url, dest, force=False, expected_sha256=None):
    """Download `url` to `dest`, resumably and idempotently.

    Skips the download when `dest` already exists and passes
    _existing_is_trustworthy (unless force). Writes to a "<dest>.part" sidecar
    and renames on success. Prefers curl/wget when present, falling back to the
    stdlib resumable downloader. With `expected_sha256` the finished file is
    hashed and a mismatch is an error (the registry carries no checksums for the
    rolling UniProt releases, but a caller that knows one can pass it)."""
    if os.path.exists(dest) and not force:
        ok, reason = _existing_is_trustworthy(dest)
        if ok:
            log.info(f'already present, skipping: {dest} '
                     f'({_human(os.path.getsize(dest))}; use --force to re-fetch)')
            return dest
        log.warning(f'{dest} {reason}; re-downloading')
        os.remove(dest)
    part = dest + '.part'
    if force:
        _remove_part(part)
    remote = _remote_identity(url)
    complete = False
    if os.path.exists(part):
        ok, reason, complete = _part_is_resumable(part, url, remote)
        if not ok:
            log.warning(f'discarding partial download {part}: {reason}; fetching afresh')
            _remove_part(part)
        elif complete:
            log.info(f'partial download {part} already holds the whole file; verifying')
        else:
            log.info(f'resuming partial download {part} ({_human(os.path.getsize(part))})')
    if not complete:
        if not os.path.exists(part):
            _write_part_meta(part, url, remote)
        meta = _read_part_meta(part) or {}
        log.info(f'downloading {url}')
        try:
            cmd = _external_downloader_cmd(url, part)
            if cmd is not None:
                rc = subprocess.run(cmd).returncode
                if rc != 0:
                    raise IOError(f'{cmd[0]} failed (exit {rc}) downloading {url}')
            else:
                _urllib_download(url, part, if_range=meta.get('etag') or meta.get('last_modified'),
                                 total_hint=(remote or {}).get('size'))
        except BaseException:
            if not os.path.exists(part):
                _remove_part(part)     # no bytes to resume: drop the record too
            raise
        size = (remote or {}).get('size')
        if size is not None and os.path.getsize(part) != size:
            have = os.path.getsize(part)
            _remove_part(part)
            raise IOError(f'incomplete download: {have} of {size} bytes for {url}; '
                          'the partial file was discarded')
    if expected_sha256:
        try:
            _verify_checksum(part, expected_sha256)
        except IOError:
            # a complete file with the wrong content can never be resumed into a
            # right one; leaving it made every later run fail on the same bytes
            _remove_part(part)
            raise
    os.replace(part, dest)
    _remove_part(part)     # the .part.json record
    log.info(f'saved {dest} ({_human(os.path.getsize(dest))})')
    _write_download_provenance(url, dest, remote)
    return dest


# hashing a multi-GB database is a full extra read; skip it above this size and
# record size-only (the operator can hash on demand)
_MAX_CHECKSUM_BYTES = 5 * 1024 ** 3


def _write_download_provenance(url, dest, remote=None):
    """Write <dest>.provenance.json recording the source URL, UTC fetch time, size,
    the upstream ETag / Last-Modified when the server gave them, and (for reasonably
    sized files) SHA-256, so a fetched database's identity is on record.
    Best-effort: a failure here never fails the download."""
    try:
        size = os.path.getsize(dest)
        checksum = provenance_module.sha256_file(dest) if size <= _MAX_CHECKSUM_BYTES else None
        info = {
            'tool': 'alienist download',
            'url': url,
            'timestamp_utc': provenance_module.utc_timestamp(),
            'size_bytes': size,
            'etag': (remote or {}).get('etag'),
            'last_modified': (remote or {}).get('last_modified'),
            'sha256': checksum,
            'sha256_skipped_reason': None if checksum is not None else 'file exceeds checksum size limit',
            'note': 'DIAMOND / sourmash versions are not pinned; record them separately if needed.',
        }
        with global_functions.atomic_write(dest + '.provenance.json') as fo:
            json.dump(info, fo, indent=2)
    except OSError as exc:
        log.warning(f'could not write download provenance for {dest}: {exc}')


# ---- building --------------------------------------------------------------

def _extract_taxdump(tarball, outdir):
    """Extract nodes.dmp/names.dmp/merged.dmp from a taxdump.tar.gz into <outdir>/taxdump."""
    dest = os.path.join(outdir, 'taxdump')
    os.makedirs(dest, exist_ok=True)
    with tarfile.open(tarball, 'r:gz') as tf:
        members = [m for m in tf.getmembers() if os.path.basename(m.name) in ('nodes.dmp', 'names.dmp', 'merged.dmp')]
        for m in members:
            m.name = os.path.basename(m.name)  # flatten; avoid path traversal
            tf.extract(m, dest, filter='data')
    log.info(f'extracted taxdump to {dest}')
    return dest


def _up_to_date(output, source):
    """Whether a built `output` exists, is non-empty and is newer than `source`."""
    try:
        return (os.path.getsize(output) > 0
                and os.path.getmtime(output) >= os.path.getmtime(source))
    except OSError:
        return False


def _build_step(module, module_args, output, source, force):
    """Run one build module unless its output is already up to date with its
    source. Rerunning `download --build` used to rebuild DIAMOND and then fail
    in `metadata`, which refuses an existing .sql."""
    if not force and _up_to_date(output, source):
        log.info(f'already built, skipping: {output} (use --force to rebuild)')
        return 0
    if force and os.path.exists(output) and module == 'metadata':
        os.remove(output)                 # metadata refuses an existing output
    return _run_module(module, module_args)


def _build_dataset(name, spec, outdir, downloaded, taxdump, threads, force=False):
    """Build the ready-to-use database for a downloaded dataset. Returns 0 on success."""
    kind = spec['build']
    if kind is None:
        zip_path = downloaded[0]
        log.info(f'{name} is already usable as a sourmash database: {zip_path}')
        log.info(f'  use it with: alienist classify --sourmash_db {zip_path} ...')
        return 0

    if kind == 'taxdump':
        _extract_taxdump(downloaded[0], outdir)
        return 0

    fasta = next((f for f in downloaded if f.endswith('.fasta.gz')), None)

    if kind == 'uniprot':
        dmnd = os.path.join(outdir, name + '.dmnd')
        log.info(f'building DIAMOND database {dmnd}')
        build_args = ['-i', fasta, '-o', dmnd]
        if threads is not None:
            build_args += ['--threads', str(threads)]
        rc = _build_step('build', build_args, dmnd, fasta, force)
        if rc != 0:
            return rc
        dat = next((f for f in downloaded if f.endswith('.dat.gz')), None)
        if dat:
            sql = os.path.join(outdir, name + '.sql')
            log.info(f'building SQLite metadata {sql}')
            rc = _build_step('metadata', ['-i', dat, '-o', sql], sql, dat, force)
            if rc != 0:
                return rc
        return 0

    if kind == 'uniref':
        # UniRef metadata needs an NCBI taxdump; fetch one automatically if absent.
        if taxdump is None:
            log.info('no --taxdump supplied; fetching an NCBI taxdump for the UniRef build')
            tb = _download_file(_TAXDUMP_URL, os.path.join(outdir, 'taxdump.tar.gz'))
            taxdump = _extract_taxdump(tb, outdir)
        # the DIAMOND database too: a UniRef build exists to be screen's
        # --fast_database, and the docs promised the .dmnd alongside the TSV
        dmnd = os.path.join(outdir, name + '.dmnd')
        log.info(f'building DIAMOND database {dmnd}')
        build_args = ['-i', fasta, '-o', dmnd]
        if threads is not None:
            build_args += ['--threads', str(threads)]
        rc = _build_step('build', build_args, dmnd, fasta, force)
        if rc != 0:
            return rc
        tsv = os.path.join(outdir, name + '.tsv')
        log.info(f'building UniRef TSV metadata {tsv}')
        return _build_step('uniref_metadata', ['-i', fasta, '-o', tsv, '--taxdump', taxdump],
                           tsv, fasta, force)

    log.error(f'unknown build kind: {kind}')
    return 1


# ---- next-step hint --------------------------------------------------------

def _next_step_hint(name, spec, outdir, built):
    """Print a copy-paste next command tailored to the dataset."""
    kind = spec['build']
    if kind == 'uniprot':
        base = os.path.join(outdir, name)
        if built:
            log.info(f'Next: alienist align -d {base}.dmnd -q query.fasta -o query.blast')
            log.info(f'      alienist parse -i query.blast -s {base}.sql -o out -b query --query query.fasta')
        else:
            fasta = os.path.join(outdir, spec['files'][0][1])
            log.info(f'Next: alienist build -i {fasta} -o {base}.dmnd   (or re-run with --build)')
    elif kind == 'uniref':
        fasta = os.path.join(outdir, spec['files'][0][1])
        if built:
            base = os.path.join(outdir, name)
            log.info(f'Next: alienist screen -q query.fasta -d <full>.dmnd -s <full metadata> '
                     f'--fast_database {base}.dmnd --fast_metadata {base}.tsv -o out -b query')
            log.info(f'      (or use {base}.tsv directly as parse --metadata_format tsv metadata)')
        else:
            log.info(f'Next: alienist uniref_metadata -i {fasta} -o {os.path.join(outdir, name)}.tsv --taxdump <dir>')
    elif kind is None:
        log.info(f'Next: alienist classify --sourmash_db {os.path.join(outdir, spec["files"][0][1])} ...')


# ---- CLI -------------------------------------------------------------------

def _print_list():
    print('Available datasets:\n')
    for name, spec in DATASETS.items():
        print(f'  {name:<14} {spec["description"]}')
    print('\nExample: alienist download swissprot -o ~/alienist_db --build')


def main(argv=None):
    logging.basicConfig(level=logging.INFO, format='[%(levelname)s] %(message)s')

    ap = argparse.ArgumentParser(description=software_description)
    ap.add_argument('dataset', nargs='?', choices=sorted(DATASETS), help='Dataset to download')
    ap.add_argument('--list', action='store_true', help='List the available datasets and exit')
    ap.add_argument('-o', '--output', default='.', help='Output directory (default: current directory)')
    ap.add_argument('--build', action='store_true', help='Also build the ready-to-use database (DIAMOND .dmnd + SQLite .sql, UniRef TSV, or extracted taxdump)')
    ap.add_argument('--taxdump', default=None, help='Path to an existing NCBI taxdump directory (nodes.dmp/names.dmp) for --build of a UniRef dataset. If omitted, one is fetched automatically')
    ap.add_argument('--force', action='store_true', help='Re-download even if the target file already exists')
    ap.add_argument('-t', '--threads', default=None, type=cli_args.positive_int, help='Threads for the DIAMOND database build step (--build with a uniprot dataset; the metadata build is single-threaded) (default: DIAMOND default)')
    args = ap.parse_args(argv)

    if args.list:
        _print_list()
        return 0
    if not args.dataset:
        ap.error('a dataset is required (or use --list)')

    spec = DATASETS[args.dataset]
    outdir = args.output
    if not os.path.exists(outdir):
        os.makedirs(outdir)

    ## download every file for the dataset
    downloaded = []
    for entry in spec['files']:
        url, filename = entry[0], entry[1]
        expected = entry[2] if len(entry) > 2 else None   # optional sha256
        try:
            downloaded.append(_download_file(url, os.path.join(outdir, filename),
                                             force=args.force, expected_sha256=expected))
        except (IOError, OSError) as e:
            log.error(f'download failed: {e}')
            return 1

    ## optionally build the ready-to-use database
    built = False
    if args.build:
        rc = _build_dataset(args.dataset, spec, outdir, downloaded, args.taxdump, args.threads,
                            force=args.force)
        if rc != 0:
            log.error('build step failed')
            return rc
        built = True

    _next_step_hint(args.dataset, spec, outdir, built)
    log.info('Done')
    return 0


if __name__ == '__main__':
    sys.exit(main())
