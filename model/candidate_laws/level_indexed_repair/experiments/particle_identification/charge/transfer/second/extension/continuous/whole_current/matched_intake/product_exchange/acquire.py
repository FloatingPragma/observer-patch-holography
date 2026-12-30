"""Exchange the caught unit for an actual blank payment at receiver C."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parent / "acquire.py"))
P, V, A, B, C = (PREV[key] for key in ("P", "V", "A", "B", "C"))
X, W, MARKER = 33360904, 32674416, 32674377
MENU = ("direct", "mixed-returned", "AA", "AB", "BA", "BB")
MODES = ("original", "replacement", "parked", "early")


def archive(priority):
    cases = {}
    for name in ("books", "anchors"):
        data = json.loads(
            gzip.decompress((HERE.parent / (name + ".json.gz")).read_bytes())
        )
        cases.update(data[str(int(priority))])
    return {key: cases["two-marks-" + key] for key in MENU}


def collect(width, reverse):
    base, ids, _ = PREV["FLIGHTS"]["apparatus"](width, reverse, None)
    from engine import FIELDS, View, native

    assert np.count_nonzero(base.stock) == base.stock.sum() == 29
    marks = np.zeros_like(base.mask)
    marks[ids[A]], marks[ids[B]] = 1, 2
    start = P.Settlement(replace(base.a, mask=marks)).advance()
    assert start.stock[ids[X]] == start.stock[ids[MARKER]] == 0
    assert tuple(P.chart(X)) == (33360993, 33360911, C)
    assert P.chart(MARKER)[start.hand[ids[MARKER]]] == W
    cases = {}
    for name, earlier in archive(reverse).items():
        recorded = cases[name] = {}
        original_cut = None
        for mode in MODES:
            b = P.reserve(start, {ids[u]: 32 for u in (V, A, B, C, X, W, MARKER)})
            view = View(*(getattr(b, f).ctypes.data for f in FIELDS))

            def mounted(word):
                args = np.array(word, dtype=np.int32)
                return native().mounted(
                    ctypes.byref(view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    args.ctypes.data,
                    len(args),
                )

            def grant(u, n=1):
                assert mounted([-ids[u] - 1, n]) == 0

            def issue(u):
                status = mounted([ids[u]])
                if status == 8:
                    return [u]
                assert status == 0
                out = int(b.words(ids[u])[-1])
                v = P.chart(u)[out % 8]
                inc = int(b.words(ids[v])[-1])
                assert (
                    b.a.priority[ids[v], inc % 8 - 3] == ids[u] and inc // 8 == out // 8
                )
                return [u, v, int(b.debit[ids[u]]), int(b.credit[ids[v]]), out // 8]

            def park(u):
                # Apart from its resident, exactly one payment is available.
                assert b.stock[ids[u]] in (1, 2)
                b.stock[ids[u]] -= 1

            grant(V, earlier["grants"].count(V))
            for u, v, ordinal, credit, keep in earlier["sales"]:
                grant(u)
                assert issue(u)[:4] == [u, v, ordinal, credit]
                if not keep:
                    park(v)
            prefix = [issue(V), issue(V)]
            assert [t[:4] for t in prefix] == earlier["release"][:2]
            assert (
                b.stock[ids[C]] == 1 and not b.credit[ids[C]] and not b.credit[ids[W]]
            )
            trial = recorded[mode] = {"prefix": prefix}

            def catch_v():
                sale = issue(V)
                assert sale[0:3] == [V, C, 3] and b.stock[ids[C]] == 2
                park(C)
                return sale

            if mode != "early":
                trial["originalArrival"] = catch_v()
            # X starts vacant; one unit establishes a resident. Its first
            # two purchases go into local trays. The third arrives at C.
            grant(X)
            sales = []
            for expected in P.chart(X):
                grant(X)
                ticket = issue(X)
                assert ticket[1] == expected and ticket[4] == 0
                sales.append(ticket)
                if expected != C:
                    park(expected)
            trial["replacementRoute"] = sales
            assert b.stock[ids[C]] == 2
            if mode in ("original", "parked"):
                park(C)  # The only working surplus here is the just-arrived X payment.
            if mode == "original":
                b.stock[ids[C]] += 1  # Return the original kept in C's separate tray.
            if mode in ("original", "replacement"):
                cut = tuple(getattr(b, f).tobytes() for f in FIELDS)
                if mode == "original":
                    original_cut = cut
                else:
                    assert (
                        cut == original_cut
                    )  # All native words and arrays, at credit 2.
                    trial["sameNativeCutAsOriginal"] = True

            trial["probe"] = issue(C)
            if mode == "early":
                trial["originalArrival"] = catch_v()
            # The independent comparison produces an actual W receipt even
            # on the arm where C could not spend. W then prices its second issue.
            grant(MARKER, 2)
            trial["marker"] = issue(MARKER)
            assert trial["marker"][:3] == [MARKER, W, 1]
            first, second = issue(W), issue(W)
            price = int(len(second) == 1)
            if price:
                grant(W)
                second = issue(W)
            assert first[0] == second[0] == W and first[2] == 1 and second[2] == 2
            trial["wIssues"] = [first, second]
            trial["secondIssuePrice"] = price
    return cases


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    assert __debug__
    results = {}
    for reverse in (False, True):
        answer = collect(4, reverse)
        assert answer == collect(7, reverse)
        results[str(int(reverse))] = answer
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All 96 native arms reproduce; the original and actual replacement agree on every native field at C credit 2."
    )
