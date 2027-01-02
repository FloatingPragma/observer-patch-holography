"""Run the same seven working registers with specified opening increments."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
CASES = run_path(str(HERE / "cases.py"))


def run(row, grant):
    sites = row["sites"]
    a = LAB["prepare"](row["level"], seed=1477, reverse_priority=row["reverse"])
    assert [a.address(u) for u in sites] == row["addresses"]
    active = np.zeros_like(a.active)
    active[sites] = True
    assert a.active[sites].all()
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    for u in sites:
        peers = [v for v in a.priority[u] if v >= 0 and active[v]]
        priority[u, :len(peers)] = peers
        near[u] = [v if active[v] else a.sink for v in a.near[u]]
    assert near[sites].tolist() == row["doors"]
    assert priority[sites].tolist() == row["inlets"]
    assert a.hand[sites].tolist() == row["first"]
    stock = active.astype(np.int32)
    stock[sites[0]] += row["funds"]
    stock[sites[-4:]] += grant
    opening = replace(
        a, active=active, near=near, priority=priority, stock=stock,
        mask=np.zeros_like(a.mask),
    )
    settle = LAB["Settlement"]
    bank = settle(opening).advance()
    other = settle(opening).advance(reverse=True)
    assert bank.settled and other.settled and np.array_equal(bank.tape, other.tape)
    assert bank.stock[a.sink] == row["funds"] + sum(grant)
    assert np.all(bank.stock[sites] == 1)
    return [bank.words(u).tobytes().hex() for u in sites]


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    data = []
    for row in CASES["openings"]():
        assert run(row, CASES["ZERO"]) == row["books"]
        data.append([run(row, q) for q in CASES["sources"](row)])
    raw = json.dumps(data, separators=(",", ":")).encode()
    path = HERE / "changes.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both traversals agree on 12 reference and 96 changed openings.")


if __name__ == "__main__":
    main()
