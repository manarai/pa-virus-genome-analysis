#!/usr/bin/env python3
"""Download the public PHAROKKA v1.8.0 reference archive in resumable chunks."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import hashlib
import os
import time
import urllib.request

URL = 'https://zenodo.org/records/17110353/files/pharokka_v1.8.0_databases.tar.gz?download=1'
SIZE = 656171247
EXPECTED_MD5 = 'a63c485241b900a11989bd1821bfbb09'
CHUNK_SIZE = 16 * 1024 * 1024
WORKERS = 6
root = Path('/home/ubuntu/pharokka_work/db')
chunks = root / 'chunks'
chunks.mkdir(parents=True, exist_ok=True)
archive = root / 'pharokka_v1.8.0_databases.tar.gz'
# Preserve a successfully downloaded prefix from the earlier single-connection attempt.
if archive.exists():
    prefix_size = archive.stat().st_size
    with archive.open('rb') as f:
        for i in range(prefix_size // CHUNK_SIZE):
            p = chunks / f'{i:03}.part'
            if not p.exists() or p.stat().st_size != CHUNK_SIZE:
                data = f.read(CHUNK_SIZE)
                p.write_bytes(data)
            else:
                f.seek(CHUNK_SIZE, os.SEEK_CUR)
    print(f'Using {prefix_size // CHUNK_SIZE} complete chunks from initial download.', flush=True)

ranges = [(i, start, min(start + CHUNK_SIZE, SIZE) - 1)
          for i, start in enumerate(range(0, SIZE, CHUNK_SIZE))]

def download(item):
    i, start, end = item
    p = chunks / f'{i:03}.part'
    goal = end - start + 1
    for attempt in range(1, 10):
        have = p.stat().st_size if p.exists() else 0
        if have == goal:
            return i, goal
        if have > goal:
            p.unlink()
            have = 0
        req = urllib.request.Request(URL, headers={'Range': f'bytes={start + have}-{end}', 'User-Agent': 'ManusPharokkaDatabaseDownloader/1.0'})
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                expected_range = f'bytes {start + have}-{end}/{SIZE}'
                if r.status != 206 or r.headers.get('Content-Range') != expected_range:
                    raise RuntimeError(f'unexpected response: {r.status} {r.headers.get("Content-Range")} wanted {expected_range}')
                with p.open('ab') as f:
                    while True:
                        b = r.read(1024 * 1024)
                        if not b:
                            break
                        f.write(b)
            if p.stat().st_size == goal:
                return i, goal
            raise IOError(f'partial chunk {p.stat().st_size}/{goal}')
        except Exception as e:
            print(f'Chunk {i}: retry {attempt} after {type(e).__name__}: {e}', flush=True)
            time.sleep(min(attempt * 3, 20))
    raise RuntimeError(f'Failed to complete chunk {i}')

with ThreadPoolExecutor(max_workers=WORKERS) as executor:
    futures = [executor.submit(download, r) for r in ranges]
    for n, future in enumerate(as_completed(futures), 1):
        i, count = future.result()
        print(f'Completed chunk {i + 1}/{len(ranges)} ({n}/{len(ranges)} finished; {count} bytes).', flush=True)

tmp = root / 'database-complete.tmp'
hash_md5 = hashlib.md5()
with tmp.open('wb') as out:
    for i, start, end in ranges:
        with (chunks / f'{i:03}.part').open('rb') as src:
            while True:
                data = src.read(4 * 1024 * 1024)
                if not data:
                    break
                out.write(data)
                hash_md5.update(data)
assert tmp.stat().st_size == SIZE, 'combined size does not match Zenodo metadata'
assert hash_md5.hexdigest() == EXPECTED_MD5, f'Checksum mismatch: {hash_md5.hexdigest()}'
tmp.replace(archive)
print(f'Archive complete: {archive}; bytes={SIZE}; verified MD5={EXPECTED_MD5}', flush=True)
