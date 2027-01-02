"""Acquire ten paid issues at both archived cuts without changing the free copy."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
Q = A["Q"]
SHORT = HERE.parents[5] / "suppliers"
FILE = HERE / "ten.json.gz"


def order(rings):
    a, b = rings[1][-3], rings[2][-3]
    x, y = rings[0][2], rings[1][2]
    return (a, a, b, b, x, x, x, y, y, y)


def chunk(batch):
    src = run_path(str(SHORT / "acquire.py"))
    lab = src["A"]
    raw = Q["load"]()
    _, readers, rings, chart, sites = Q["LAB"]["layout"](batch[0][0])
    u, _, p, _ = readers[1]
    slot = 3 + chart[u][1].index(p)
    out = []
    for n, scan, key, initial, appointments in batch:
        assert n == batch[0][0]
        bank, nodes, early = lab["prepare"](
            n, bool(scan), chart, sites, rings, key, lab["SP"]["RIG"]["TABLE"]
        )
        row = raw[f"{n}/{scan}"][key]
        assert early == row[0]
        pages, _ = Q["validate_release"](chart, rings, key, row)
        assert initial == [
            [int(bank.stock[nodes[v]]), int(bank.hand[nodes[v]])] for v in sorted(chart)
        ]
        start = bank.credit + bank.debit

        def page(v):
            i = nodes[v]
            return bank.words(i)[start[i] :].tobytes()

        buys = []
        for k in (1, 2):
            while page(u).count(slot) < k:
                assert not bank.settled
                bank.advance(limit=1, reverse=bool(scan))
            assert [len(page(v)) for v in sorted(chart)] == appointments[k - 1][0]
            assert all(pages[v].startswith(page(v)) for v in chart)
            buys.append(src["purchase"](bank, nodes, order(rings)))
        bank.advance(reverse=bool(scan))
        assert bank.settled and all(pages[v] == page(v) for v in chart)
        if key == "---":
            print(n, scan, key, [bid.count(8) for bid, _ in buys], flush=True)
        out.append([n, scan, key, buys])
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = A["openings"]()
    with ProcessPoolExecutor(max_workers=4) as pool:
        groups = pool.map(chunk, [rows[i : i + 16] for i in range(0, len(rows), 16)])
        results = [r for group in groups for r in group]
    data = json.dumps(results, separators=(",", ":"), sort_keys=True).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(FILE.read_bytes()) == data
    print(len(results), sha256(data).hexdigest())
