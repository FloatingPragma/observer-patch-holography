"""Acquire ordinary test books after fixing the exterior reader and its predictions."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "hidden.json.gz"
SEEDS = range(86107, 86113)


def replay():
    experiment = run_path(str(HERE / "hidden.py"))
    sample = experiment["meter"]["sample"]
    _, hidden, _, panel = experiment["chart"]()
    dist = sample["region"]["region"]["region"](sample["CENTRE"], 120)
    cert = sample["region"]["certificate"]()
    assert all(cert[h] < 144 or d == 120 for h, d in dist.items())
    assert max(dist[u // 2] for u in hidden | panel) <= 17
    for seed in SEEDS:
        first, inner = sample["capture"](202, seed, False, dist)
        second, outer = sample["capture"](202, seed, True, dist)
        assert first == second
        print(seed, flush=True)
        yield seed, inner, outer, {u: first[u] for u in sorted(hidden | panel)}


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
