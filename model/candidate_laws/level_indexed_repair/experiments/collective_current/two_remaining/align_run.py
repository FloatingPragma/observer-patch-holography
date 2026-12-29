"""Fetch only neighbours of six readers at the edge of the ordinary sample."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
sample = run_path(str(HERE / "moments_run.py"))
region = sample["region"]["region"]
EDGE = (130188, 130838, 130839, 124584, 124587, 124596)
FILE = HERE / "neighbours.json.gz"


def rings():
    dist = region["region"](sample["CENTRE"], 124)
    seen = set(EDGE)
    groups = []
    for _ in range(4):
        extra = {v for u in seen for v in region["contacts"](u) if v >= 0} - seen
        groups.append(sorted(u for u in extra if dist[u // 2] > 17))
        seen.update(extra)
    return groups


def capture(seed, radius, reverse, dist, keep):
    prepare = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
    trial, ix = prepare(seed, radius, dist)
    trial.advance(limit=100, reverse=reverse)
    rows = {str(u): trial.words(2 * ix[u // 2] + u % 2).tobytes().hex() for u in keep}
    trial.advance(reverse=reverse)
    assert trial.settled
    return rows, trial.fingerprint()


def replay():
    certificate = sample["region"]["certificate"](149)
    dist = region["region"](sample["CENTRE"], 124)
    assert all(certificate[h] < 149 for h in dist)
    keep = [u for ring in rings() for u in ring]
    assert 100 + max(dist[u // 2] for u in keep) < 122
    for seed in sample["SEEDS"]:
        first, inner = capture(seed, 122, False, dist, keep)
        second, outer = capture(seed, 124, True, dist, keep)
        assert first == second
        print(seed, len(first), flush=True)
        yield seed, inner, outer, first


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
