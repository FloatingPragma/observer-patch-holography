"""Repeat the intervention in a different order with a later threshold."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def slots(panel):
    rows = panel["P"]["slots"](False)
    for u in (3, 10):
        rows[u] = rows[u][::-1]
    for u in (8, 23):
        rows[u] = rows[u][1:] + rows[u][:1]
    return rows


def menu(panel):
    for pair, first, prep in product(panel["PAIRS"], (19, 40), (1, 2)):
        for hand in panel["openings"](pair):
            yield pair, (2, *hand[1:7], 0), first, prep


def record():
    c = run_path(str(HERE / "acquire.py"))
    d, a = c["D"], c["A"]
    base = a["R"]["A"]["apparatus"](False)
    priority = base.priority.copy()
    for u, row in slots(d).items():
        priority[u, :len(row)] = row
        assert tuple(v for v in priority[u] if v >= 0) == row
    base = replace(base, priority=priority)
    readers = {}
    for pair in ((40, 19), (38, 3)):
        reg, idx = a["R"]["SWAP"](base, *pair)
        ids = {u: int(idx[u]) for u in c["IDS"]}
        assert ids[pair[0]] == 0 and reg.bea == ids[pair[1]]
        assert all(reg.address(ids[u]) == base.address(u) for u in ids)
        readers[pair] = reg, ids
    data = []
    for key in menu(d):
        trials = []
        for pair, device in readers.items():
            args = (*device, *key, 51, 0)
            row = c["run"](*args, False, pair)
            assert row == c["run"](*args, True, pair)
            trials.append(row)
        (at, raw, f, sale), (pos, books, g, bought) = trials
        assert (at, raw, sale) == (pos, books, bought)
        data.append([*key, at, raw, f, g, sale])
        if len(data) % 81 == 0:
            print(len(data), flush=True)
    assert len(data) == 648
    raw = json.dumps(data, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    path = HERE / "mixed.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    record()
