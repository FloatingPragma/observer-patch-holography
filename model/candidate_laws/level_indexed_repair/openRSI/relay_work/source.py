"""Measure at the source before the pulse, then continue the untouched original."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "acquire.py"))
D, A, IDS = (C[k] for k in ("D", "A", "IDS"))


def collect(thresholds=range(48, 95), name="source.json.gz", keys=None):
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    data = []
    cache = {}
    if keys is None:
        keys = D["singles"]()
    for pr, pair, hand, first in keys:
        if pr not in cache:
            a, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
            cache[pr] = a, {u: int(idx[u]) for u in IDS}
        for prep in (1, 2):
            for m in thresholds:
                args = (*cache[pr], pair, hand, first, prep, m, 0)
                row = C["run"](*args, False)
                assert row == C["run"](*args, True)
                data.append([pr, pair, hand, first, prep, m, *row])
        if not len(data) % 24 or len(keys) == 20:
            print(len(data), flush=True)
    assert len(data) == 2 * len(keys) * len(thresholds)
    raw = json.dumps(data, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    path = HERE / name
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())


if __name__ == "__main__":
    collect()
