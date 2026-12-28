"""Mount two disjoint panels on native Level 202 clearances. Replay every byte."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import acquire as lab  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402

A = sorted(lab.Q)
B = sorted(lab.SITES - set(A))
sphere = lab.physical
MENU = {
    "blank": [],
    "left": [lab.COMMON[-2]],
    "right": [lab.COMMON[-1]],
    **{k: lab.MENU[k][0] for k in ("plus", "minus", "neutral", "opposite", "triple", "mixed")},
}


def snapshot(bank, ids, start, roster):
    books = {}
    for i in np.flatnonzero(bank.credit + bank.debit != start):
        i = int(i)
        u = 2 * bank.a.names[i // 2] + i % 2
        doors = sphere.chart(u)
        incoming = tuple(
            2 * bank.a.names[j // 2] + j % 2
            for j in map(int, bank.priority[i]) if j >= 0
        )
        assert set(incoming) == {v for v in doors if not sphere.drain(v // 2)}
        assert roster.setdefault(u, (doors, incoming)) == (doors, incoming)
        raw = bank.words(i)[int(start[i]):].tobytes()
        for word in raw:
            if word < 3:
                v = doors[word]
                assert bank.near[i, word] == (bank.a.sink if sphere.drain(v // 2) else ids[v])
            assert word < 6
        books[u] = raw.hex()
    return books


def probe(base, ids, roster, late):
    budget = {ids[u]: 2 for u in A + B}
    bank = sphere.reserve(base, budget)
    start = bank.credit + bank.debit
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    for j, panel in enumerate((A, A, B) if late else (A, B, A)):
        sphere.advance_reserved(bank, {ids[u]: 1 if panel is A else 2 for u in panel}, limit=0)
        for u in panel:
            site = np.array([ids[u]], dtype=np.int32)
            err = native().mounted(
                ctypes.byref(view), bank.a.sink, bank.a.bea,
                bank.front.shape[1], site.ctypes.data, 1,
            )
            assert err == 0 or (j == 0 and err == 8)
    words = snapshot(bank, ids, start, roster)
    cut = bank.credit + bank.debit
    bank.advance()
    tail = snapshot(bank, ids, cut, roster)
    free = sphere.reserve(base, budget)
    sphere.advance_reserved(free, budget)
    assert bank.settled and free.settled
    assert np.array_equal(bank.sent, free.sent)
    return dict(words=words, tail=tail)


def openings(mesh, ids):
    yield "guide", mesh, MENU, (False,)
    for k in range(6):
        stock = np.zeros_like(mesh.stock)
        hand = mesh.hand.copy()
        for j, u in enumerate(sorted(lab.SITES)):
            stock[ids[u]] = (j + k) % 2
            hand[ids[u]] = (int(hand[ids[u]]) + k // 2) % 3
        yield str(k), replace(mesh, stock=stock, hand=hand), MENU, (False,)
    for u in A:
        for i, v in enumerate(sphere.chart(u)):
            if not sphere.drain(v // 2):
                continue
            hand = mesh.hand.copy()
            witness = sphere.chart(u)[i - 1]
            for t in A:
                hand[ids[t]] = next(k for k, w in enumerate(sphere.chart(t)) if w != witness)
            hand[ids[u]] = (i - 1) % 3
            stock = np.zeros_like(mesh.stock)
            yield str(u), replace(mesh, stock=stock, hand=hand), {
                "empty": [], "fill": [u]
            }, (False, True)


def run(width):
    rosters = [{}, {}]
    cases = {}
    for r, roster in enumerate(rosters):
        mesh, ids, _ = lab.assemble(width, r, False)
        for label, opening, menu, timings in openings(mesh, ids):
            parked = sphere.Settlement(opening).advance()
            for name, grants in menu.items():
                base, prep = lab.measure(parked, ids, grants, roster)
                for late in timings:
                    cases[f"{r}/{label}/{name}/{int(late)}"] = dict(
                        prep=prep, **probe(base, ids, roster, late)
                    )
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = run(7)
    assert result == run(10)
    path = HERE / "books.json.gz"
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if args.record and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(result["cases"]), "mounted readings, each on both collars.")
