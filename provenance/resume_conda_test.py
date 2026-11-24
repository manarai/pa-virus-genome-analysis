#!/usr/bin/env python3
"""Resume two interrupted clean-cache package downloads; test provenance only.

This records the recovery attempted in this sandbox, not the general setup path.
Run from the repository root after the clean-cache attempt has created work/fresh_mamba.
"""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import Request, urlopen
import time

LOCK = Path('environment/linux-aarch64-explicit.txt')
CACHE = Path('work/fresh_mamba/pkgs')
NAMES = ('mmseqs2-18.8cc5c-h7645e38_0.tar.bz2', 'openjdk-25.0.2-hd4191a3_26.conda')
CHUNK = 8 * 1024 * 1024


def resume(line):
    url, expected = line.split('#', 1)
    parsed = urlparse(url)
    path = CACHE / parsed.scheme / parsed.netloc / parsed.path.lstrip('/')
    with urlopen(Request(url, headers={'Range': 'bytes=0-0'}), timeout=45) as r:
        total = int(r.headers['Content-Range'].rsplit('/', 1)[1])
    if path.stat().st_size > total:
        raise RuntimeError(f'Unexpected oversize archive: {path.name}')
    while path.stat().st_size < total:
        start = path.stat().st_size
        end = min(start + CHUNK, total) - 1
        for attempt in range(1, 7):
            try:
                request = Request(url, headers={'Range': f'bytes={start}-{end}', 'User-Agent': 'PAvirusReproTest/1'})
                with urlopen(request, timeout=60) as response:
                    wanted = f'bytes {start}-{end}/{total}'
                    if response.status != 206 or response.headers.get('Content-Range') != wanted:
                        raise RuntimeError('Unexpected range response')
                    data = response.read()
                    if len(data) != end - start + 1:
                        raise IOError('Short read')
                with path.open('ab') as out:
                    out.write(data)
                print(path.name, path.stat().st_size, '/', total, flush=True)
                break
            except Exception as err:
                print(path.name, 'attempt', attempt, type(err).__name__, str(err), flush=True)
                if attempt == 6:
                    raise
                time.sleep(min(attempt * 2, 10))
    digest = sha256()
    with path.open('rb') as f:
        for data in iter(lambda: f.read(4 * 1024 * 1024), b''):
            digest.update(data)
    if digest.hexdigest() != expected:
        raise RuntimeError(f'Final SHA-256 mismatch: {path.name}')
    print(path.name, 'SHA-256 verified', flush=True)


lines = [line for line in LOCK.read_text().splitlines()
         if any('/' + name + '#' in line for name in NAMES)]
if len(lines) != len(NAMES):
    raise SystemExit('The expected locked package URLs were not found')
with ThreadPoolExecutor(max_workers=2) as pool:
    list(pool.map(resume, lines))
