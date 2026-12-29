"""Move the five native marks, keeping the complete Level 3 opening and rule."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from hashlib import sha256
import json
import lzma
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import VERSION, Settlement, prepare


def capture(workers=2):
    a = prepare(level=3, stock=4, placement=1, seed=1477)
    control = Settlement(a).advance()
    old = runpy.run_path(str(HERE.parent / "read.py"))
    settings, sources, fingerprint, books = next(old["archive"]())
    assert VERSION == "level_indexed_repair/0.1" and settings == (1477, 1, False)
    assert a.sources == sources and control.settled and control.fingerprint() == fingerprint
    sites = np.flatnonzero(a.active)
    assert sites.tolist() == sorted(books) and len(sites) == 2550
    size = int(len(sites))
    offsets = control.start[sites, None] + np.arange(270)
    assert np.all(np.diff(control.start)[sites] >= 270)
    base = control.tape & 7
    words = base[offsets]
    assert all(bytes(words[i]) == bytes(w & 7 for w in bytes.fromhex(books[h][2]))
               for i, h in enumerate(sites))
    incoming = words >= 3
    credits = incoming.cumsum(axis=1)
    rows = np.arange(size)

    def launch(start):
        senders = sites[start:start + 5].tolist()
        mark = np.zeros_like(a.mask)
        mark[senders] = [1, 2, 4, 8, 16]
        trial = replace(a, sources=senders, mask=mark)
        bank = Settlement(trial).advance()
        assert bank.settled and np.array_equal(bank.start, control.start)
        assert np.array_equal(bank.tape & 7, base)
        if start % 500 == 0 or start + 5 == size:
            replay = Settlement(trial).advance(reverse=True)
            assert replay.settled and replay.fingerprint() == bank.fingerprint()
        marked = bank.tape[offsets] >> 3
        first = []
        for j in range(5):
            matches = incoming & ((marked & (1 << j)) != 0)
            k = matches.argmax(axis=1)
            assert matches[rows, k].all()
            dates = credits[rows, k].copy()
            assert 0 < dates.min() <= dates.max() < 256
            dates[start + j] = 0  # Omit each source's reading of its own bit.
            first.append(dates.astype(np.uint8).tobytes())
        return bank.fingerprint(), b"".join(first)

    table, runs = [], []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, (digest, row) in enumerate(pool.map(launch, range(0, size, 5)), 1):
            runs.append(digest)
            table.append(row)
            if i % 50 == 0:
                print(i, "settled preparations", flush=True)
    data = b"".join(table)
    return data, {"control": fingerprint, "runs": runs, "sha256": sha256(data).hexdigest()}


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for new records.")
    raw, manifest = capture()
    file, index = HERE / "credits.xz", HERE / "manifest.json"
    if sys.argv[1:] and not file.exists() and not index.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw))
        with index.open("x", encoding="utf-8", newline="\n") as out:
            json.dump(manifest, out, indent=2)
            out.write("\n")
    assert lzma.decompress(file.read_bytes()) == raw
    assert json.loads(index.read_bytes()) == manifest
    print(len(manifest["runs"]), file.stat().st_size, manifest["sha256"])


if __name__ == "__main__":
    main()
