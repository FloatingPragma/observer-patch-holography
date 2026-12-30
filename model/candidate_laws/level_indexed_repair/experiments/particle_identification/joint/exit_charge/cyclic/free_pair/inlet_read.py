"""Audit the entire cut, both local sides of the common inlet and the delayed reports."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
I = run_path(str(HERE / "inlet.py"))
PAIR = run_path(str(HERE / "read.py"))


def audit(level, data):
    n, gate, turn = I["ANCHORS"][level]
    r = {int(k): row for k, row in data["roster"].items()}
    assert len(r) == len(data["roster"])
    g = I["mount"](n, r.__getitem__, gate, turn)
    assert set(r) == set(g.values()) and g[I["GATE"]] == gate
    inlet = g[I["INLET"]]
    source = {g[p] for p in I["head"]((1, 1))[0]}
    assert len(source) == 14 and inlet not in source
    for u, row in r.items():
        assert len(row) == 3
        for v in row:
            if v is not None:
                assert v % 2 != u % 2
                if v in r:
                    assert u in r[v]

    runs = data["cases"]
    assert set(runs) == {key for key, _ in I["releases"]()}
    comparisons = {}
    local = {}
    for key, (delays, lower, upper, present) in I["releases"]():
        h, x, d, z = I["layout"](n, delays, lower, upper)
        hands = {g[u]: g[v] for u, v in h.items()}
        donors, obs, ends = ([g[u] for u in row] for row in (x, d, z))
        count = sum(present)
        assert len(runs[key]) == 2
        for rev, saved in enumerate(runs[key]):
            books = {int(u): bytes.fromhex(b) for u, b in saved.items()}
            assert len(saved) == len(books)
            assert books == PAIR["replay"](r, hands, donors, present, ends, bool(rev))

            # Check the whole boundary in each direction using issued tickets.
            crossing = [(u, r[u][side]) for u, book in books.items() for side in book
                        if side < 3 and ((u in source) != (r[u][side] in source))]
            assert crossing == [(gate, inlet)]*count
            priority = sorted((v for v in r[inlet] if v is not None), reverse=rev)
            receipt = priority.index(gate) + 3
            k = r[inlet].index(hands[inlet])
            assert books[inlet] == bytes([receipt, k, receipt, (k+1) % 3][:2*count])
            actual = [PAIR["coincidence"]([i >= 3 for i in books[u][:2]]) for u in obs]
            if count == 2:
                assert sum(i < 3 for u in source for i in books.get(u, b"")) == 28
                assert sum(map(len, books.values())) == 2*(12 + lower + upper + 24*n)
                gap = 20 if delays == (1, 1) else 24
                assert actual == [gap == lower - upper + 1]*n
            else:
                assert not any(actual) and all(len(books[u]) == 2 for u in obs)
            receiver = {u: b for u, b in books.items() if u not in source}
            comparisons[lower, upper, present, rev, delays] = receiver
            source_books = {u: b for u, b in books.items() if u in source}
            assert local.setdefault((delays, present, rev), source_books) == source_books

    for (lo, hi, funded, rev, mode), a in comparisons.items():
        if mode != (1, 1):
            continue
        b = comparisons[lo, hi, funded, rev, (2, 0)]
        assert set(a) == set(b)
        assert all(sorted(a[u]) == sorted(b[u]) for u in a)
        changed = {u for u in a if a[u] != b[u]}
        if sum(funded) == 1:
            assert not changed
        elif (lo, hi) == (30, 9):
            assert changed == {obs[0]} and a[obs[0]][0] != b[obs[0]][0]
        else:
            assert changed == set(obs)
    return gate, inlet, obs


def check():
    data = json.loads(gzip.decompress((HERE / "inlet.json.gz").read_bytes()))
    assert set(data) == set(map(str, I["ANCHORS"]))
    for label, block in data.items():
        print(label, *audit(int(label), block))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
