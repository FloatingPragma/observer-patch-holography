"""Identify the complete family of positive adjacent-receipt clocks at 3."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "period.py"))
A = P["A"]
SHA = "7b1ece6ea85bbc25e7ecb94576feb72259e4f5c9217df93e2f62a0cd0acc0b88"


def third():
    raw = lzma.decompress((HERE / "63444.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    data = json.loads(raw)
    cal = A["load"](63427)
    assert data["options"] == dict(level=0, seed=63444, placement=1, stock=1,
                                   reverse_priority=False)
    assert data["sources"] == [12] and data["extra"] == 72000
    assert all(data[k] == cal[k] for k in ("law", "graph", "names", "intake", "sink"))
    A["match"](data, A["tape"](data), deposits={12: 72000})
    return data


def words(data, payer):
    slot = data["intake"][3].index(payer)
    book = bytes.fromhex(data["tape"][3])
    slots = bytes(x % 8-3 for x in book if x % 8 >= 3)
    count = data["extra"]//3
    cuts = [i for i, x in enumerate(slots) if x == slot][:count]
    assert len(cuts) == count
    return slots, Counter(slots[i:j] for i, j in pairwise(cuts))


def row(word):
    pairs = Counter(pairwise(word+word[:1]))
    return tuple(pairs[a, b] for a in range(3) for b in range(3))


def rank(rows):
    basis = {}
    for vec in sorted(rows):
        v = list(map(F, vec))
        for i in sorted(basis):
            v = [x-v[i]*y for x, y in zip(v, basis[i], strict=True)]
        if any(v):
            i = next(i for i, x in enumerate(v) if x)
            basis[i] = [x/v[i] for x in v]
    return len(basis)


def rate(a, b, phases):
    return int(a >= b)+phases[b]-phases[a]


def check():
    equations = set()
    for data in (P["load"](63430), P["load"](63436), third()):
        assert data["intake"][3] == [0, 6, 12]
        slots, counts = words(data, data["sources"][0])
        equations.update(map(row, counts))
        print(data["options"]["seed"], dict(counts), rank(equations))
    assert set(counts) == {bytes(x) for x in ([2], [2, 0], [2, 1], [2, 0, 1])}
    assert len(equations) == rank(equations) == 7
    others = set()
    for seed, (s, _, _, _) in P["PLANS"].items():
        if 3 in s or seed in (63430, 63436):
            continue
        data = P["load"](seed)
        for payer in s:
            _, seen = words(data, payer)
            others.update(map(row, seen))
    assert others <= equations
    clocks = [(0, F(1, 3), F(2, 3)), (0, F(1, 4), F(3, 4))]
    for phases in clocks:
        table = [rate(a, b, phases) for a in range(3) for b in range(3)]
        assert min(table) > 0
        assert all(sum(x*y for x, y in zip(r, table, strict=True)) == 1 for r in equations)
    i = next(i for i, (a, b) in enumerate(pairwise(slots)) if a != b)
    a, b = slots[i:i+2]
    assert (i+1, i+2, a, b) == (4, 5, 2, 0)
    assert [rate(a, b, p) for p in clocks] == [F(1, 3), F(1, 4)]
    print(i+1, i+2, a, b, [rate(a, b, p) for p in clocks])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
