"""Two native replays on nested regions of the Level 202 sphere."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
region = run_path(str(HERE / "gap_region.py"))
FILE = HERE / "windows.json.gz"
TAIL = HERE / "promises.json.gz"


def prepare_region(seed, radius, dist):
    from engine import Settlement, VERSION
    from opening import Opening, _check_contacts

    assert VERSION == "level_indexed_repair/0.1"
    homes = [0, 3] + sorted(h for h, d in dist.items() if d <= radius)
    index = {h: i for i, h in enumerate(homes)}
    sink = 2 * len(homes)
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    active = np.zeros(sink + 1, dtype=bool)
    for h, i in index.items():
        if h % 257 == 139:
            continue
        for b in (0, 1):
            u = 2 * i + b
            active[u] = True
            for k, v in enumerate(region["neighbours"](h)):
                if v in index and v % 257 != 139:
                    near[u, k] = 2 * index[v] + 1 - b
    _check_contacts(near, active, sink)
    priority = np.sort(near, axis=1)
    priority[priority == sink] = -1
    hands = np.random.default_rng(seed).integers(3, size=2 * max(dist) + 2, dtype=np.int32)
    addresses = [2 * h + b for h in homes for b in (0, 1)]
    hand = np.r_[hands[addresses], np.int32(0)]
    mesh = Opening(202, 1, seed, homes, [], 2 * index[3] + 1, near, sink,
                   4 * active.astype(np.int32), hand, active,
                   np.zeros(sink + 1, np.uint8), priority, None)
    return Settlement(mesh), index


def capture(seed, radius, reverse, dist):
    bank, index = prepare_region(seed, radius, dist)
    saved, tails, start = {}, {}, 0
    for level, _, keep, t in region["WINDOWS"]:
        bank.advance(limit=t - start, reverse=reverse)
        assert not bank.settled
        saved[level] = {u: bank.words(2 * index[u // 2] + u % 2).tobytes().hex()
                        for u in region["panel"](keep)}
        bank.advance(limit=2, reverse=reverse)
        tails[level] = {u: bank.words(2 * index[u // 2] + u % 2).tobytes().hex()[len(saved[level][u]):]
                        for u in region["panel"](keep - 2)}
        start = t + 2
    bank.advance(reverse=reverse)
    assert bank.settled
    return saved, bank.fingerprint(), tails


def check_five(seed, raw, tail):
    """Use the ordinary full screen constructor including all five source labels."""
    from engine import Settlement, prepare

    bank = Settlement(prepare(5, seed=seed, stock=4)).advance(limit=10)
    assert all(bank.words(u).tobytes().hex() == w for u, w in raw.items())
    bank.advance(limit=2)
    assert all(bank.words(u).tobytes().hex() == raw[u] + w for u, w in tail.items())
    bank.advance()
    assert bank.settled
    print("Whole Level 5", seed, bank.fingerprint(), flush=True)


def replay():
    dist = region["certificate"]()
    records, tails = {}, {}
    for seed in range(83201, 83209):
        words, small, suffix = capture(seed, 56, False, dist)
        other, large, check = capture(seed, 60, True, dist)
        assert words == other and suffix == check
        tails[seed] = suffix
        if "--full" in sys.argv:
            check_five(seed, words[5], suffix[5])
        records[seed] = dict(words=words, inner=small, outer=large)
        print(seed, small[:12], large[:12], flush=True)
    return [json.dumps(row, sort_keys=True, separators=(",", ":")).encode()
            for row in (records, tails)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--full"]):
        raise SystemExit("Enable assertions. Run without options to verify both regions.")
    sys.path.insert(0, str(HERE.parents[2]))
    for file, raw in zip((FILE, TAIL), replay(), strict=True):
        print(file.name, sha256(raw).hexdigest())
        if "--record" in sys.argv and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
