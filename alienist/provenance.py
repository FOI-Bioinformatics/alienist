#!/usr/bin/env python3
"""Shared provenance helpers for a reproducible, auditable forensic record.

Alienist is used in a biodefense / forensic context, so a run must be traceable to
the exact inputs, tool versions and parameters that produced it. These helpers give
every command a common way to record input checksums, external-tool versions, and
the execution environment. Pure standard library; failures degrade to None rather
than aborting a run.
"""

import datetime
import hashlib
import os
import platform
import shutil
import subprocess


def sha256_file(path, _chunk=1024 * 1024):
    """Streaming SHA-256 of a file, or None if it cannot be read. Never buffers the
    whole file, so it is safe on multi-GB databases."""
    if not path or not os.path.exists(path):
        return None
    h = hashlib.sha256()
    try:
        with open(path, 'rb') as fo:
            for block in iter(lambda: fo.read(_chunk), b''):
                h.update(block)
    except OSError:
        return None
    return h.hexdigest()


# hashing is a full extra read of the file; above this size record size-only.
# Matches the download module's cap. A TrEMBL-scale metadata database would
# otherwise add hours of pure hashing to every parse run.
MAX_CHECKSUM_BYTES = 5 * 1024 ** 3


def file_provenance(path, checksum=True, max_checksum_bytes=MAX_CHECKSUM_BYTES):
    """{path, size_bytes, sha256} for an input file. sha256 is None when the file
    is absent, checksum=False, or the file exceeds max_checksum_bytes (a
    sha256_skipped_reason field says which)."""
    if path and os.path.exists(path):
        size = os.path.getsize(path)
        skipped = None
        digest = None
        if not checksum:
            skipped = 'checksum disabled'
        elif max_checksum_bytes is not None and size > max_checksum_bytes:
            skipped = f'file exceeds checksum size limit ({max_checksum_bytes} bytes)'
        else:
            digest = sha256_file(path)
        return {'path': path, 'size_bytes': size, 'sha256': digest,
                'sha256_skipped_reason': skipped}
    return {'path': path, 'size_bytes': None, 'sha256': None,
            'sha256_skipped_reason': None}


def utc_timestamp():
    """Current UTC time as an ISO-8601 string with a trailing Z."""
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def git_commit(cwd=None):
    """Best-effort short git commit of the working tree (the installed source), or
    None when not in a git checkout / git is unavailable."""
    cwd = cwd or os.path.dirname(os.path.abspath(__file__))
    try:
        out = subprocess.run(['git', '-C', cwd, 'rev-parse', 'HEAD'],
                             capture_output=True, text=True, timeout=5)
        if out.returncode == 0:
            return out.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def diamond_version():
    """The installed DIAMOND version string (e.g. '2.1.19'), or None if diamond is
    not on PATH."""
    if shutil.which('diamond') is None:
        return None
    try:
        out = subprocess.run(['diamond', 'version'], capture_output=True, text=True, timeout=10)
        if out.returncode == 0:
            # "diamond version 2.1.19"
            parts = out.stdout.split()
            return parts[-1] if parts else out.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def environment():
    """Execution environment: python version, platform, and the git commit of the
    installed alienist source."""
    return {
        'python': platform.python_version(),
        'platform': platform.platform(),
        'git_commit': git_commit(),
    }


def alignment_provenance_status(align_info, input_alignment):
    """Classify an alignment's provenance sidecar against the alignment file
    that is actually being parsed.

    Returns (status, detail):
      'absent'     no sidecar next to the alignment
      'unreadable' a sidecar exists but is not valid JSON / not an object
      'matched'    the sidecar's recorded alignment_output checksum (or, when the
                   checksum was skipped for size, its size) equals the input's
      'stale'      they differ: the alignment was regenerated or edited after the
                   sidecar was written, so the recorded DIAMOND command/version
                   describe a different file
      'unverified' neither checksum nor size is available on one side
    """
    if align_info is None:
        return 'absent', 'no .align_info.json sidecar next to the alignment'
    if not isinstance(align_info, dict):
        return 'unreadable', 'sidecar is not a JSON object'
    recorded = align_info.get('alignment_output') or {}
    if not isinstance(recorded, dict):
        return 'unreadable', 'sidecar alignment_output is not an object'
    actual = input_alignment or {}
    rec_sha, act_sha = recorded.get('sha256'), actual.get('sha256')
    if rec_sha and act_sha:
        if rec_sha == act_sha:
            return 'matched', 'sha256 equal'
        return 'stale', f'sha256 differs (sidecar {rec_sha[:12]}..., alignment {act_sha[:12]}...)'
    rec_size, act_size = recorded.get('size_bytes'), actual.get('size_bytes')
    if rec_size is not None and act_size is not None:
        if rec_size == act_size:
            return 'matched', 'size equal (checksum unavailable)'
        return 'stale', f'size differs (sidecar {rec_size} bytes, alignment {act_size} bytes)'
    return 'unverified', 'no checksum or size recorded to compare'
