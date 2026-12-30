"""Isolate the two science deposits with six paid markers after a common command."""

import ctypes
from dataclasses import replace
import gzip
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
BENCH = run_path(str(BASE["STATIC"] / "mass_support/one_grant/acquire.py"))["BENCH"]

DONORS = list(combinations(range(6), 2))
WORD = (0, 1, 3, 4)


def acquire(width):
    # The native bench installs its local engine before acquisition.
    from engine import FIELDS, View, native

    mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    ref = BASE["load"](BASE["PAIR"])
    names = ref["sites"][:12] + ref["sites"][12::2]
    assert len(names) == len(set(names)) == 18
    loc = [ids[n] for n in names]
    by_id = {v: u for u, v in ids.items()}
    chart = {u: [[by_id.get(int(k)) for k in mesh.near[ids[u]]],
                 [by_id.get(int(k)) for k in mesh.priority[ids[u]]]]
             for u in names}
    ring, catchers, couriers = loc[:6], loc[6:12], loc[12:]
    hands = np.zeros_like(mesh.hand)
    stock = np.zeros_like(mesh.stock)
    stock[ring] = 1
    stock[couriers] = 2
    for j, u in enumerate(couriers):
        hands[u] = list(mesh.near[u]).index(catchers[j])
        assert u != ring[j]
    # Size native memory for exactly the eighteen participating local books.
    # The upper bound is loose. No bound is used to choose a job or result.
    bank = BENCH["S"].Settlement(replace(mesh, stock=np.zeros_like(stock),
                                        mask=np.zeros_like(mesh.mask)))
    capacity = np.zeros_like(bank.debit)
    capacity[loc] = 256
    bank.start = np.r_[np.int64(0), np.cumsum(capacity)]
    bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
    assert not set(loc) & {0, bank.a.bea, bank.a.sink}
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))

    def mounted(actions):
        batch = np.asarray(actions, dtype=np.int32)
        assert native().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                bank.front.shape[1], batch.ctypes.data, len(batch)) == 0

    def issue(sources):
        mounted([x for s in sources for x in (-ring[s] - 1, 1)])
        while active := [u for u in ring if bank.stock[u] > 1]:
            mounted(active)
        assert (bank.stock[ring] == 1).all()

    frames, catalog, numbers = [], [], {}
    roots = BASE["ROOTS"]()
    # Every twentieth registered opening and both end cases. Membership is
    # independent of the science response or the preliminary command.
    selected = sorted({0, 319, *range(0, 320, 20)})
    fresh = [bank.sent, bank.credit, bank.debit, bank.page, bank.known, bank.mask]
    for idx in selected:
        h = roots[idx]
        for i, u in enumerate(ring):
            v = (ring[(i - 1) % 6], ring[(i + 1) % 6], catchers[i])[h[i]]
            hands[u] = list(mesh.near[u]).index(v)
        row = []
        for word, pair in product(((), WORD), DONORS):
            for arr in fresh:
                arr[loc] = 0
            bank.stock[loc] = stock[loc]
            bank.hand[loc] = hands[loc]
            for s in word:
                issue((s,))
            mounted(couriers)
            issue(pair)
            pages = tuple(bank.words(i).tobytes().hex() for i in loc)
            assert sum(len(v) // 2 for v in pages) == int((bank.credit + bank.debit).sum())
            if pages not in numbers:
                numbers[pages] = len(catalog)
                catalog.append(pages)
            row.append(numbers[pages])
        frames.append(row)
    return dict(names=names, chart=chart, selected=selected, books=catalog, trials=frames)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record can create a missing archive.")
    data = acquire(4)
    other = acquire(6)
    assert all(data[k] == other[k] for k in ("names", "selected", "books", "trials"))
    for u in data["names"]:
        assert data["chart"][u] == other["chart"][u]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "held.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as sink:
            sink.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Two collars reproduced", len(data["trials"]) * 30, "paid-marker pair trials.")
