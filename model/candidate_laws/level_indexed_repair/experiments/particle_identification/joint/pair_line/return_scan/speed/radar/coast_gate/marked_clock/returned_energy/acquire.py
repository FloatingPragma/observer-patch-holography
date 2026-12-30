"""Use the previously escrowed V receipt as the only science input on W's coast."""

from contextlib import contextmanager
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
LAB = M["BASE"]
DRV = LAB["DRIVE"]
W, V, K, J, X, H, S = [
    M[k] if k in M else LAB[k] for k in ("W", "V", "K", "J", "X", "H", "S")
]
COAST = LAB["RADAR"]["SCIENCE"][3:]
OLD = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


def local_books(b, origin, names):
    return {
        str(names[int(i)]): b.words(i)[origin[i] :].tobytes().hex()
        for i in np.flatnonzero(b.credit + b.debit != origin)
    }


@contextmanager
def seventh(ids):
    """Branch at a fixed W reading after any original K receipt has been parked."""
    fork, native = LAB["FORK"], DRV["native"]
    advance = native().advance
    state = {}
    w, h = ids[W], ids[H]

    def start(parent):
        b = fork(parent)
        state.update(bank=b, origin=b.credit + b.debit)
        return b

    def step(*args):
        b = state["bank"]
        if "cut" not in state:
            slot = 3 + list(b.priority[w]).index(h)
            page = b.words(w)[state["origin"][w] :]
            if sum(int(t) % 8 == slot for t in page) == 7:
                state["cut"] = fork(b)
        return advance(*args)

    LAB["FORK"] = start
    DRV["native"] = lambda: SimpleNamespace(advance=step)
    try:
        yield state
    finally:
        LAB["FORK"], DRV["native"] = fork, native


def prepare(width, sense, source):
    op, ids = LAB["cut"](width, sense, source)
    with seventh(ids) as state:
        original = M["shot"](op, ids, "clock")
    assert json.loads(json.dumps(original)) == OLD[f"{sense}/{source}/clock"]
    names = {int(i): u for u, i in ids.items()}
    b = state["cut"]
    prefix = local_books(b, state["origin"], names)
    for u, word in prefix.items():
        assert original["pages"][int(u)].startswith(word)
    hold = [event for event in original["custody"] if event[0] == "hold"]
    assert bool(hold) == (source != "miss")
    assert int(b.stock[ids[V]]) == 1
    assert b.near[ids[V], b.hand[ids[V]]] == ids[COAST[1]]
    return b, ids, names, prefix, hold


def assay(cut, ids, names, released, fresh, x_bid, quiet=False):
    b = LAB["FORK"](cut)
    origin = b.credit + b.debit
    w, v, k, x, h, s = (ids[u] for u in (W, V, K, X, H, S))
    total = int(b.stock.sum())
    b.stock[b.a.sink] -= released
    b.stock[v] += released + fresh
    b.stock[x] += x_bid
    assert int(cut.stock[x]) in (0, 1)
    periods = {h: int((cut.stock[h] - 1) // 3), s: int((cut.stock[s] - 1) // 3)}
    assert periods == {h: 10, s: 8}, periods
    reserve = {}
    if quiet:
        for motor, turns in periods.items():
            amount = 3 * turns
            b.stock[motor] -= amount
            b.stock[b.a.sink] += amount
            reserve[str(names[motor])] = amount
        periods = {h: 0, s: 0}
        assert max(int(b.stock[i]) for i in range(b.a.sink) if i != v) <= 1
    retire, gauge = [], []
    view = DRV["View"](*(getattr(b, f).ctypes.data for f in DRV["FIELDS"]))
    step = DRV["native"]().advance
    for _ in range(60):
        prior = b.credit + b.debit
        err = step(ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1)
        assert err == 0
        words = {
            int(i): [int(y) for y in b.words(i)[prior[i] :]]
            for i in np.flatnonzero(prior != b.credit + b.debit)
        }

        def issues(i):
            return [
                (int(b.near[i, y % 8]), y // 8) for y in words.get(i, ()) if y % 8 < 3
            ]

        def collect(i, j, label, kind):
            slot = 3 + list(b.priority[j]).index(i)
            assert label * 8 + slot in words[j]
            assert b.stock[j] >= 1
            b.stock[j] -= 1
            b.stock[b.a.sink] += 1
            retire.append([kind, names[i], names[j], label])

        for m in (h, s):
            outs = issues(m)
            if outs and periods[m]:
                assert len(outs) == 3 and {j for j, _ in outs} == set(b.near[m])
                for j, label in outs:
                    collect(m, j, label, "clock")
                periods[m] -= 1
        # Only the enrolled first V door launches onto the nine-contact guide.
        for j, label in issues(v):
            if j != ids[COAST[1]]:
                assert j in (w, k)
                collect(v, j, label, "V-side")
        for j, label in issues(x):
            collect(x, j, label, "X-probe")
        # Every free S→W deposit once the regular motor is over stays available
        # to fund an actual W issue. Retire the resulting product at its payee.
        for j, label in issues(w):
            collect(w, j, label, "W-job")
        if issues(s) and all(j == w for j, _ in issues(s)):
            gauge.extend([[names[s], names[j], label] for j, label in issues(s)])
        assert int(b.stock.sum()) == total + fresh + x_bid
        if b.settled:
            break
    assert b.settled and periods[h] == periods[s] == 0
    changed_stock = {
        str(names[int(i)]): int(b.stock[i] - cut.stock[i])
        for i in np.flatnonzero(b.stock[:-1] != cut.stock[:-1])
    }
    watched = set(int(i) for i in np.flatnonzero(origin != b.credit + b.debit)) | {
        v,
        x,
        w,
    }

    def chart(i):
        return [[names.get(int(j)) for j in a[i]] for a in (b.near, b.priority)]

    return dict(
        words=local_books(b, origin, names),
        chart={str(names[i]): chart(i) for i in watched},
        retired=retire,
        final_receipts=gauge,
        changed_stock=changed_stock,
        target=[int(cut.stock[x]), int(b.stock[x]), int(cut.hand[x]), int(b.hand[x])],
        escrow=released,
        external=[fresh, x_bid],
        reserve=reserve,
        sink_delta=int(b.stock[-1] - cut.stock[-1]),
    )


def capture():
    width_data = []
    for width in (8, 9):
        data = {}
        for sense in (-1, 1):
            for source in ("direct", "mirror", "miss"):
                cut, ids, names, prefix, hold = prepare(width, sense, source)
                arms = {"park": (0, 0, 0), "replace": (0, 1, 0)}
                if hold:
                    arms.update(
                        {"single": (1, 0, 0), "two": (1, 1, 0), "three": (1, 2, 0)}
                    )
                    arms.update(
                        {
                            "quiet-single": (1, 0, 0, True),
                            "quiet-park": (0, 0, 0, True),
                            "quiet-local": (0, 1, 0, True),
                        }
                    )
                    for bid in (1, 2, 3):
                        arms[f"target{bid}"] = (1, 0, bid)
                else:
                    arms["target1"] = (0, 0, 1)
                print(width, sense, source, flush=True)
                data[f"{sense}/{source}"] = dict(
                    prefix=prefix,
                    hold=hold,
                    arms={
                        key: assay(cut, ids, names, *params)
                        for key, params in arms.items()
                    },
                )
        width_data.append(data)
    assert width_data[0] == width_data[1]
    return width_data[0]


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "coasts.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Both collars reproduced all optical prefixes, isolated coasts and residual work purchases."
    )
