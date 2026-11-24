#!/usr/bin/env python3
"""Download and verify the public PHAROKKA v1.8.0 database archive, with resume support."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import md5, sha256
from pathlib import Path
import time
import urllib.request

URL = 'https://zenodo.org/records/17110353/files/pharokka_v1.8.0_databases.tar.gz?download=1'
SIZE = 656171247
MD5 = 'a63c485241b900a11989bd1821bfbb09'
SHA256 = 'd3c1de69c3ee00583fd8c2a3292766d61175403daad4e254376984a5c579df3f'
CHUNK = 16 * 1024 * 1024
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('directory', type=Path, help='directory for archive and resumable chunks')
parser.add_argument('--workers', type=int, default=6)
args = parser.parse_args()
if args.workers < 1 or args.workers > 12:
    parser.error('workers must be from 1 through 12')
args.directory.mkdir(parents=True, exist_ok=True)
archive = args.directory / 'pharokka_v1.8.0_databases.tar.gz'
parts = args.directory / '.download_chunks'

def checksums(path):
    h1, h2 = sha256(), md5()
    with path.open('rb') as fh:
        for b in iter(lambda: fh.read(4 * 1024 * 1024), b''):
            h1.update(b)
            h2.update(b)
    return h1.hexdigest(), h2.hexdigest()

if archive.is_file() and archive.stat().st_size == SIZE:
    if checksums(archive) == (SHA256, MD5):
        print(f'Existing archive already matches expected SHA-256 and MD5: {archive}')
        raise SystemExit(0)
    raise SystemExit(f'Existing complete archive failed checksum; move it aside: {archive}')

parts.mkdir(parents=True, exist_ok=True)
# An interrupted earlier single-file download can supply complete leading chunks.
if archive.exists():
    prefix = archive.stat().st_size
    with archive.open('rb') as source:
        for i in range(prefix // CHUNK):
            p = parts / f'{i:03}.part'
            data = source.read(CHUNK)
            if not p.exists() or p.stat().st_size != CHUNK:
                p.write_bytes(data)
    print(f'Reusing {prefix // CHUNK} full chunks from the partial archive.', flush=True)
ranges = [(i, start, min(start + CHUNK, SIZE) - 1)
          for i, start in enumerate(range(0, SIZE, CHUNK))]

def download(item):
    i, start, end = item
    path = parts / f'{i:03}.part'
    expected = end - start + 1
    for attempt in range(1, 11):
        have = path.stat().st_size if path.exists() else 0
        if have == expected:
            return i
        if have > expected:
            path.unlink()
            have = 0
        req = urllib.request.Request(URL, headers={'Range': f'bytes={start + have}-{end}',
                                                   'User-Agent': 'PharokkaDatabaseDownload/1.0'})
        try:
            with urllib.request.urlopen(req, timeout=90) as response:
                wanted = f'bytes {start + have}-{end}/{SIZE}'
                if response.status != 206 or response.headers.get('Content-Range') != wanted:
                    raise RuntimeError(f'Unexpected range response: {response.status} {response.headers.get("Content-Range")}')
                with path.open('ab') as out:
                    for b in iter(lambda: response.read(1024 * 1024), b''):
                        out.write(b)
            if path.stat().st_size == expected:
                return i
            raise IOError(f'Incomplete chunk {path.stat().st_size}/{expected}')
        except Exception as err:
            print(f'Chunk {i}: retry {attempt} after {type(err).__name__}: {err}', flush=True)
            time.sleep(min(attempt * 3, 20))
    raise RuntimeError(f'Could not complete chunk {i}; rerun to resume')

with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = [executor.submit(download, item) for item in ranges]
    for n, future in enumerate(as_completed(futures), 1):
        future.result()
        print(f'Completed {n}/{len(ranges)} chunks.', flush=True)

tmp = args.directory / 'database-complete.tmp'
with tmp.open('wb') as out:
    for i, _, _ in ranges:
        with (parts / f'{i:03}.part').open('rb') as source:
            for b in iter(lambda: source.read(4 * 1024 * 1024), b''):
                out.write(b)
if tmp.stat().st_size != SIZE or checksums(tmp) != (SHA256, MD5):
    raise SystemExit('Archive failed size or checksum verification; no database was extracted')
tmp.replace(archive)
print(f'Verified database archive: {archive}')
