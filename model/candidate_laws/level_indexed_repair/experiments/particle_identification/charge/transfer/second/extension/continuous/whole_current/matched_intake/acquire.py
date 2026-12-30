"""Matched admissions and return tickets at the positive Level 202 donor."""

from dataclasses import replace
import argparse
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
FLIGHTS = run_path(str(HERE.parents[1] / "acquire.py"))
P = FLIGHTS["physical"]
V, A, B, C = 32674326, 32674323, 32674325, 32674321
CASES = ("direct", "mixed", "AA", "AB", "BA", "BB", "mixed-returned")


def collect(width, reverse, anchors=False):
    base, ids, _ = FLIGHTS["apparatus"](width, reverse, None)
    assert base.stock.sum() == np.count_nonzero(base.stock) == 29
    names = {j: u for u, j in ids.items()}
    assert all(base.a.stock[ids[u]] == 1 for u in (V, A, B, C))
    assert [P.chart(u)[base.hand[ids[u]]] for u in (V, A, B)] == [A, V, V]
    from engine import FIELDS, View, native

    marked = np.zeros_like(base.mask)
    marked[ids[A]] = 1
    tagged = P.Settlement(replace(base.a, mask=marked)).advance()
    distinct_marks = marked.copy()
    distinct_marks[ids[B]] = 2
    distinguished = P.Settlement(replace(base.a, mask=distinct_marks)).advance()
    studies = [
        ("", base, CASES),
        ("marked-", tagged, ("direct", "mixed", "mixed-returned")),
        ("two-marks-", distinguished, ("AA", "AB", "BA", "BB")),
    ]
    if anchors:
        studies = [("two-marks-", distinguished, ("direct", "mixed-returned"))]
    out = {}
    for key, case, opening in (
        (prefix + case, case, opening)
        for prefix, opening, menu in studies
        for case in menu
    ):
        b = P.reserve(opening, {ids[u]: 40 for u in (V, A, B, C)})
        view = View(*(getattr(b, f).ctypes.data for f in FIELDS))
        grants, sales = [], []

        def apply(cmd):
            arr = np.array(cmd, dtype=np.int32)
            assert (
                native().mounted(
                    ctypes.byref(view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    arr.ctypes.data,
                    len(arr),
                )
                == 0
            )

        def grant(u):
            apply([-ids[u] - 1, 1])
            grants.append(u)

        def issue(u):
            apply([ids[u]])
            side = int(b.words(ids[u])[-1]) % 8
            v = P.chart(u)[side]
            slot = int(b.words(ids[v])[-1]) % 8 - 3
            assert b.a.priority[ids[v], slot] == ids[u]
            return [u, v, int(b.debit[ids[u]]), int(b.credit[ids[v]])]

        def buy(u, keep=True):
            grant(u)
            ticket = issue(u)
            sales.append([*ticket, keep])
            if not keep:
                assert ticket[1] != V
                b.stock[ids[ticket[1]]] -= 1
            return ticket

        grant(V)
        if case.startswith("direct"):
            grant(V)
            grant(V)
        elif case.startswith("mixed"):
            for u in (A, B):
                assert buy(u)[1] == V
                if case.endswith("returned"):
                    for _ in range(2):
                        buy(u, False)
        else:
            first, last = ({"A": A, "B": B}[k] for k in case)
            assert buy(first)[1] == V
            for _ in range(2):
                buy(first, False)
            assert buy(last)[1] == V

        assert b.stock[ids[V]] == 4 and b.hand[ids[V]] == base.hand[ids[V]]
        assert np.array_equal(
            b.stock - base.stock, 3 * (np.arange(b.stock.size) == ids[V])
        )
        intake = int(b.credit[ids[V]])
        before = b.credit + b.debit
        release = [issue(V) for _ in range(3)]
        assert tuple(t[1] for t in release) == (A, B, C) and b.stock[ids[V]] == 1
        b.progress[1] = 0
        assert (
            native().advance(
                ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], False, -1
            )
            == 0
        )
        assert b.settled
        books = {}
        for u in np.flatnonzero(b.debit + b.credit != before):
            code = b.words(int(u))[before[u] :].tobytes().hex()
            v = names[int(u)]
            doors = P.chart(v)
            slots = [names.get(int(z)) for z in b.a.priority[u]]
            books[v] = [code, list(doors), slots]
        out[key] = dict(
            grants=grants, sales=sales, intake=intake, release=release, books=books
        )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--anchors",
        action="store_true",
        help="apply both provenance marks to the two calibration preparations",
    )
    args = parser.parse_args()
    assert __debug__
    data = {}
    for reverse in (False, True):
        answer = collect(4, reverse, args.anchors)
        assert answer == collect(7, reverse, args.anchors)
        data[str(int(reverse))] = answer
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("anchors.json.gz" if args.anchors else "books.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both calibration preparations reproduced."
        if args.anchors
        else "Fourteen preparations replayed on two collars and two incoming priorities."
    )
