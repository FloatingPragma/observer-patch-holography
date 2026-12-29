"""Acquire fresh two-label encounters on the unchanged optical work apparatus."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "capture.py"))
LAB = BASE["LAB"]
Q, R, X, L, A, P, S = 32676871, 32676866, 32676889, 32676876, 32676894, 102, 97


def authored(bank, ids):
    found = {}
    for u, i in ids.items():
        w = int(bank.page[i, 0])
        if w:
            h, lane = bank.a.address((w & 0xFFFFFFFF) - 1)
            found[str(u)] = [2 * int(h) + lane, w >> 32]
    return found


def blank(mesh):
    b = LAB["SP"]["Settlement"](mesh).advance()
    assert b.settled and not LAB["book"](b)
    return b


def candidates(caught, ids):
    mesh = caught.a
    stock = caught.stock.copy()
    stock[ids[X]] = 0
    h = caught.hand.copy()
    h[ids[A]] = (h[ids[A]] - 1) % 3
    assert LAB["peers"](A)[h[ids[A]]] == X
    local, link = BASE["travel"](blank(replace(mesh, stock=stock, hand=h)), ids, [A])
    assert set(link) == {A, X}
    h = caught.hand.copy()
    h[ids[P]] = (h[ids[P]] - 1) % 3
    assert LAB["peers"](P)[h[ids[P]]] == S
    stock[ids[S]] = 0
    cold = blank(replace(mesh, stock=stock, hand=h))
    parked, empty = BASE["travel"](cold, ids, [X])
    assert empty == {}
    direct, pilot = BASE["travel"](parked, ids, [P])
    vacant, other = BASE["travel"](cold, ids, [P])
    assert pilot == other and set(pilot) == {P, S}
    return {"flight": caught, "local": local, "direct": direct, "vacant": vacant}


def price_x(bank, ids):
    trial = LAB["reserve"](bank, [ids[X], ids[X]])
    for cost in range(3):
        if cost:
            LAB["admit"](trial, [ids[X]], limit=0)
        if LAB["ATTEMPT"](trial, ids[X]):
            word = int(trial.words(ids[X])[-1])
            v = LAB["peers"](X)[word & 7]
            return [cost, word, int(trial.words(ids[v])[-1])]
    raise AssertionError("Two grants failed.")


def run(width):
    out = {}
    for sense in (-1, 1):
        standard, ids, old = BASE["mounted"](width, sense, "flight", X)
        prior = LAB["book"](standard)
        assert all(u not in prior for u in (Q, R, L, P, S))
        for mode, source_bit, guard_bit in (
            ("guard", 2, 4),
            ("open", 2, 0),
            ("one", 0, 4),
        ):
            marks = standard.a.mask.copy()
            for u, bit in ((Q, source_bit), (R, 1), (L, guard_bit)):
                marks[ids[u]] = bit
            initial = blank(
                replace(standard.a, stock=standard.opening_stock.copy(), mask=marks)
            )
            caught, science = BASE["travel"](initial, ids, [1940])
            assert science == prior and BASE["capacity"](caught) == BASE["capacity"](
                standard
            )
            assert (
                np.array_equal(caught.mask, marks)
                and not np.any(caught.page)
                and not np.any(caught.known)
            )
            rows = {}
            for kind, b in candidates(caught, ids).items():
                assert (
                    np.array_equal(b.mask, marks)
                    and not np.any(b.page)
                    and not np.any(b.known)
                )
                if kind != "vacant":
                    assert BASE["capacity"](caught) == BASE["capacity"](b)
                assert b.progress[0] % 2 == 1 and np.array_equal(caught.hand, b.hand)
                assert (b.stock[ids[Q]], b.stock[ids[R]], b.stock[ids[X]]) == (
                    0,
                    1,
                    int(kind != "vacant"),
                )
                result, words = BASE["travel"](b, ids, [Q, Q])
                pages = authored(result, ids)
                names = set(words) | {Q, R, X, L, P, S, A}
                rows[kind] = dict(
                    words=words,
                    pages=pages,
                    earlier={u: b.words(ids[u]).tobytes().hex() for u in names},
                    setup={
                        u: [int(b.stock[ids[u]]), int(b.hand[ids[u]])] for u in names
                    },
                    lane=int(b.progress[0]) % 2,
                    price=price_x(b, ids),
                )
            out[f"{sense}/{mode}"] = dict(ref=old, rows=rows)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(3)
    assert data == run(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Two physical collars matched all original flights, local controls and secondary captures."
    )
