"""An interior window with the same observations on Levels 9 through 202."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
region = run_path(str(HERE / "gap_region.py"))
FILE = HERE / "joint_sphere.jsonl.gz"
SEEDS = range(83401, 83406)


def certificate(radius=144):
    grid = region["grid"]
    dist = region["region"](65535, radius + 6)
    assert 3 < min(dist) and max(dist) < 4**8
    for level in range(9, 203):
        assert not grid["protected"](level).intersection(dist)
    for h, d in dist.items():
        if d < radius:
            for k, v in enumerate(region["neighbours"](h)):
                assert v in dist
                w, back = grid["peer"]({}, 8, h, k)
                assert w == v and region["neighbours"](v)[back] == h
    return dist


def capture(seed, radius, reverse, dist):
    bank, ix = run_path(str(HERE / "gap_cones.py"))["prepare_region"](seed, radius, dist)

    def inside():
        return {str(2 * h + b): bank.words(2 * ix[h] + b).tobytes().hex()
                for h, d in dist.items() if d <= 37 and h % 257 != 139 for b in (0, 1)}

    bank.advance(limit=103, reverse=reverse)
    start = inside()
    bank.advance(limit=3, reverse=reverse)
    stop = inside()
    assert not bank.settled
    bank.advance(reverse=reverse)
    assert bank.settled
    return {u: [s, stop[u][len(s):]] for u, s in start.items()}, bank.fingerprint()


def replay(save):
    dist = certificate()
    digest = sha256()
    with gzip.open(FILE, "xb" if save else "rb") as f:
        for seed in SEEDS:
            panel, first = capture(seed, 144, False, dist)
            other, second = capture(seed, 150, True, dist)
            assert panel == other
            line = json.dumps([seed, first, second, panel], sort_keys=True,
                              separators=(",", ":")).encode() + b"\n"
            if save:
                f.write(line)
            else:
                assert f.readline() == line
            digest.update(line)
            print(seed, first, second, flush=True)
        if not save:
            assert f.read(1) == b""
    print(digest.hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options to verify both radii.")
    sys.path.insert(0, str(HERE.parents[2]))
    replay(bool(sys.argv[1:]))
