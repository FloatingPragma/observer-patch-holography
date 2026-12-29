"""Buy equal localized work at different radii and redeem every exterior deposit."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import ctypes, gzip, json, sys

import numpy as np

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "guide_modes/acquire.py"))
PROFILES = {
    "base": {},
    "source": {4: 6},
    "one": {5: 6},
    "two": {6: 6},
    "four": {8: 6},
    "split": {4: 3, 8: 3},
}
SALE = 36


def mounted(b, items):
    v = G["View"](*(getattr(b, k).ctypes.data for k in G["FIELDS"]))
    arr = np.array(items, dtype=np.int32)
    return G["native"]().mounted(
        ctypes.byref(v), b.a.sink, b.a.bea, b.front.shape[1], arr.ctypes.data, len(arr)
    )


def words(bank, cut=None):
    if cut is None:
        cut = np.zeros_like(bank.credit)
    return {
        str(u): bank.words(int(u))[cut[u] :].tobytes().hex()
        for u in np.flatnonzero(bank.credit + bank.debit - cut)
    }


def price(b, outer):
    q = G["reserve"](b, {u: SALE + 1 for u in outer})
    start = q.debit + q.credit
    costs = []
    for u in outer:
        grants = 0
        for _ in range(SALE):
            while True:
                status = mounted(q, [u])
                if status == 0:
                    break
                assert status == 8
                G["advance_reserved"](q, [u], limit=0)
                grants += 1
        costs.append(grants)
    return dict(bids=costs, words=words(q, start))


def acquire(level):
    m = G["prepare"](level, placement=1)
    path, sides = G["GUIDE"](m)
    book = {}
    roster = set()
    hand = np.zeros_like(m.hand)
    for j, u in enumerate(path):
        hand[u] = (list(m.near[u]).index(sides[j][0]) + 1) % 3
    for i in (11, 19):
        s = sides[i][0]
        v = next(v for v in m.near[s] if v != path[i])
        hand[s] = (list(m.near[s]).index(v) + 1) % 3
    for on in (False, True):
        pockets = [sides[11][0]] + ([sides[19][0]] if on else [])
        workers = [*path, *pockets]
        outer = sorted({int(v) for u in workers for v in m.near[u]} - set(workers))
        assert m.sink not in outer
        assert all(m.sink not in m.near[u] for u in outer)
        for u in [*workers, *outer]:
            roster.update([u, *map(int, m.near[u])])
        stocks = np.zeros_like(m.stock)
        stocks[workers] = 1
        cold = G["Settlement"](
            replace(m, stock=stocks, hand=hand, mask=np.zeros_like(m.mask))
        ).advance()
        pane = dict(
            workers=workers, outer=outer, reference=price(cold, outer), cases={}
        )
        for name, extras in PROFILES.items():
            turns = {u: 9 + extras.get(i - 15, 0) for i, u in enumerate(path)}
            for u, i in zip(pockets, (11, 19)):
                turns[u] = turns[path[i]] // 3
            funding = {
                u: 3 * turns[u] - sum(turns.get(int(v), 0) for v in m.near[u])
                for u in path
            }
            assert min(funding.values()) >= 0
            b = G["reserve"](cold, funding)
            G["advance_reserved"](b, funding, limit=0)
            # Only the working guide can pay; every exterior receiver holds its deposits.
            while True:
                tasks = [u for u in workers for _ in range(min(3, int(b.stock[u]) - 1))]
                if not tasks:
                    break
                assert mounted(b, tasks) == 0
            assert all(
                b.stock[u] == 1 and b.hand[u] == hand[u] and b.debit[u] == 3 * turns[u]
                for u in workers
            )
            pane["cases"][name] = dict(
                admissions=[funding[u] for u in path],
                science=words(b),
                sale=price(b, outer),
            )
        book["on" if on else "off"] = pane
    return dict(
        path=path,
        pockets=[sides[i][0] for i in (11, 19)],
        panels=book,
        chart={int(u): [m.near[u].tolist(), m.priority[u].tolist()] for u in roster},
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(l): acquire(l) for l in (3, 202)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Repeated all localized work and exterior purchases on both guide mountings.")
