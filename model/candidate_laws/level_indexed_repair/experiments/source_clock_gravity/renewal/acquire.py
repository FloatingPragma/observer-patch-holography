"""Archive the first closed receipt windows of four stations on full Level 0."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import VERSION, Settlement, prepare
from reference import run

PAIRS = {1: (2, 10), 7: (2, 8), 13: (2, 22), 3: (6, 12)}


def settle(seed, dose, gates=None, reverse=False, scalar=False):
    a = prepare(level=0, stock=2, seed=seed, placement=1, reverse_priority=reverse)
    a.stock[2], a.stock[30] = dose, 6 - dose
    if gates:
        h, x, y, z = gates
        a.hand[[*PAIRS[h], h]] = [x, y, z]
    bank = Settlement(a).advance()
    assert VERSION == "level_indexed_repair/0.1" and bank.settled
    digest = bank.fingerprint()
    replay = Settlement(a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    if scalar:
        for name, value in run(a).items():
            assert np.array_equal(value, getattr(bank, name)), name
    # Retain exact receiver prefixes and each neighbour's first issue block.
    prefixes, payers = [], {}
    for h in PAIRS:
        record = bank.words(h)[:4].tobytes()
        end = next(i for i, w in enumerate(record) if w % 8 < 3)
        prefixes.append(record[:end+1].hex())
        for s in a.priority[h].tolist():
            assert s >= 0
            payers[s] = bank.words(s)[:min(3, a.stock[s]-1)].tobytes().hex()
    return digest, prefixes, [payers[s] for s in sorted(payers)]


def capture():
    a = prepare(level=0, stock=2, placement=1)
    sites = sorted({s for h in PAIRS for s in a.near[h].tolist()})
    assert all(a.active[s] and s != 30 for s in sites)
    contacts = {str(s): a.near[s].tolist() for s in (*PAIRS, *sites)}
    grid = []
    digest = sha256()
    for reverse, seed in enumerate((1477, 31091)):
        for h, dose in product(PAIRS, (2, 3, 4)):
            for trits in product(range(3), repeat=3):
                d, local, paid = settle(seed, dose, (h, *trits), bool(reverse),
                                        scalar=(trits == (0, 0, 0)))
                digest.update(bytes.fromhex(d))
                grid.append([reverse, h, dose, trits, local, paid])
    series = []
    for seed in range(51000, 67384):
        for dose in (2, 3, 4):
            d, local, paid = settle(seed, dose, scalar=(seed % 1024 == 0))
            digest.update(bytes.fromhex(d))
            series.append([local, paid])
        if (seed - 50999) % 4096 == 0:
            print(seed, flush=True)
    return dict(contacts=contacts, grid=grid, series=series, runs=digest.hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    data = capture()
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "windows.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data["grid"]), len(data["series"]), data["runs"], sha256(raw).hexdigest(),
          file.stat().st_size)
