"""Capture ordinary local reports and compare both native traversals."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "moments.json.gz"
SEEDS = range(86101, 86107)
FIRST, LAST = 56, 100
CENTRE = 61797
region = run_path(str(HERE / "joint_sphere.py"))


def capture(level, seed, reverse, dist):
    from engine import prepare, Settlement

    if level == 2:
        run = Settlement(prepare(2, seed=seed))
        keep = {u: u for u in range(run.a.sink) if run.a.active[u]}
    else:
        constructor = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
        run, ix = constructor(seed, 120 if reverse else 118, dist)
        keep = {2 * h + b: 2 * ix[h] + b for h, d in dist.items()
                if d <= 17 and h % 257 != 139 for b in (0, 1)}
    grid = region["region"]["grid"]
    for u, i in keep.items():
        assert run.a.address(i) == [str(u // 2), u % 2]
        for k, v in enumerate(run.a.near[i]):
            peer = grid["door"](level, u, k)[0]
            if v == run.a.sink:
                assert grid["drains"](level, peer)
            else:
                assert run.a.address(v) == [str(peer // 2), peer % 2]

    lengths = {u: [] for u in keep}
    for t in range(FIRST, LAST + 1):
        run.advance(limit=FIRST if t == FIRST else 1, reverse=reverse)
        assert not run.settled
        for u, i in keep.items():
            lengths[u].append(len(run.words(i)))
    pages = {}
    for u, i in keep.items():
        row = lengths[u]
        advances = "".join(str(b - a) for a, b in zip(row, row[1:]))
        assert len(advances) == LAST - FIRST and set(advances) <= set("0123")
        pages[u] = [run.words(i).tobytes().hex(), advances]
    run.advance(reverse=reverse)
    assert run.settled
    return pages, run.fingerprint()


def replay():
    certificate = region["certificate"]()
    dist = region["region"]["region"](CENTRE, 120)
    assert all(certificate[h] < 144 or d == 120 for h, d in dist.items())
    for level in (2, 202):
        for seed in SEEDS:
            pages, first = capture(level, seed, False, dist)
            copied, other = capture(level, seed, True, dist)
            assert pages == copied
            if level == 2:
                assert first == other
            print(level, seed, flush=True)
            yield level, seed, [first, other], pages


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay()), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
