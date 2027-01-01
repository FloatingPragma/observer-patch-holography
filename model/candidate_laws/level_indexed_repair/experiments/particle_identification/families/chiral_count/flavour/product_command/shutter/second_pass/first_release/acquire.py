"""Release the occupied catcher without an order command on two bounded collars."""

from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
S, LAB, NATIVE, SHUTTER, TARGET = (
    OLD[k] for k in ("S", "LAB", "NATIVE", "SHUTTER", "TARGET")
)


def acquire(radius):
    mesh, ids, _ = LAB["MOUNT"]["apparatus"](radius)
    names = {i: u for u, i in ids.items()}
    donors, sources, routes = SHUTTER["layout"](TARGET)
    active = {TARGET, *donors, *(v for path in routes for v in path)}
    active.update(v for helper, author, _, _ in sources for v in (helper, author))
    hand, stock, marks = (np.zeros_like(v) for v in (mesh.hand, mesh.stock, mesh.mask))
    stock[[ids[u] for u in active - {TARGET}]] = 1
    for u in donors:
        hand[ids[u]] = S.chart(u).index(TARGET)
    for helper, author, courier, slot in sources:
        bit = slot & -slot
        marks[ids[author]], marks[ids[helper]] = bit, slot - bit
        hand[ids[helper]] = S.chart(helper).index(author)
        hand[ids[author]] = S.chart(author).index(courier)

    def panel(bank):
        words = NATIVE["delta"](bank, np.zeros_like(bank.credit))
        pages = {}
        for home in words:
            slots = {
                str(SHUTTER["PAIRS"][k]): [
                    names[(int(n) & 0xFFFFFFFF) - 1],
                    int(n) >> 32,
                ]
                for k, n in enumerate(bank.page[ids[int(home)]])
                if n
            }
            if slots:
                pages[home] = slots
        assert not any(
            getattr(bank, k).any()
            for k in ("known", "offer", "ack", "front", "direct", "first")
        )
        funding = {
            f"{names[u]}/{j}": list(ns) for (u, j), ns in bank.funding_log.items()
        }
        return dict(
            words=words,
            pages=pages,
            funding=funding,
            collected=int(bank.stock[mesh.sink]),
        )

    def fund(b, u):
        S.advance_reserved(b, [ids[u]], limit=0)

    def pay(b, u, dest=None, grant=True):
        if dest is not None:
            assert S.chart(u)[int(b.hand[ids[u]])] == dest
        if grant:
            fund(b, u)
        assert NATIVE["mounted"](b, [ids[u]]) == 0

    def release(b):
        def free(reverse):
            copy = S.reserve(b, [])
            S.advance_reserved(copy, reverse=reverse)
            assert max(copy.stock[: mesh.sink]) <= 1
            return panel(copy)

        result = free(False)
        assert free(True) == result
        return result

    output = []
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for flip, old in zip((False, True), prior, strict=True):
        priority = mesh.priority
        if flip:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        cold = S.Settlement(
            replace(mesh, hand=hand, stock=stock, mask=marks, priority=priority)
        ).advance()
        assert not len(cold.tape)
        base = S.reserve(cold, {ids[u]: 30 for u in active})
        pay(base, donors[2], TARGET)
        for _ in range(2):
            pay(base, donors[2])
        for helper, author, courier, _ in sources:
            pay(base, helper, author)
            pay(base, author, courier)
        for u in donors:
            pay(base, u, TARGET)
        for u in donors:
            pay(base, TARGET, u, grant=False)

        def prepare(omit=None):
            b = S.reserve(base, [])
            for i, u in enumerate(donors):
                pay(b, u)
                pay(b, u, grant=i != omit)
                assert S.chart(u)[int(b.hand[ids[u]])] == TARGET
                assert b.stock[ids[u]] == 4 - int(i == omit)
            assert b.stock[ids[TARGET]] == 1
            return b

        ready = prepare()
        assert panel(ready) == old["ready"]
        assert [names[v] for v in priority[ids[TARGET]]] == old["priority"][str(TARGET)]
        cases = {}
        for permutation in permutations(range(3)):
            name = "".join(map(str, permutation))
            b = S.reserve(ready, [])
            for i in permutation:
                fund(b, donors[i])
            before = panel(b)
            released = release(b)
            for i in permutation:
                pay(b, donors[i], TARGET, grant=False)
            assert panel(b) == old["trials"][name][0]
            cases[name] = dict(before=before, free=released, serial=release(b))
        variants = []
        for i in (0, 1):
            b = prepare(i)
            before = panel(b)
            changed = release(b)
            fund(b, donors[i])
            variants.append(dict(before=before, free=changed, restored=release(b)))
        output.append(dict(cases=cases, plain=release(ready), variants=variants))
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = acquire(8)
    assert acquire(10) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both collar widths and both traversal directions agree.")
