"""Read the first-pair pages and restored job on the original optical flight."""

import ctypes
from dataclasses import replace
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ORIG = run_path(str(HERE.parent / "acquire.py"))
BOARD, LAB, N, R = (ORIG[k] for k in ("BOARD", "LAB", "NATIVE", "R"))
X = R["X"]
FILTERS = {
    "empty": (7, 0, 0, 0),
    "AB": (1, 2, 4, 0),
    "AC": (1, 4, 2, 0),
    "both": (1, 2, 1, 4),
}
HELD = {"BC": (2, 4, 1, 0)}
PAIRS = [(1 << i) | (1 << j) for i, j in combinations(range(5), 2)]


def prepare(width, sense, setting):
    mesh, ids, src, gates, trigger, first = BOARD["board"](width, sense)
    path = BOARD["flight"](sense)
    blocked = set(BOARD["flight"](1)) | set(BOARD["flight"](-1)) | set(R["SPARE"])
    blocked.update(u for route in R["PATHS"] for u in route)
    blocked.update(R["OPT"]["SITES"])
    blocked.update(u for tree in [src, *gates] for branch in tree for u in branch)
    g1, g2, filt, end = gates
    begin, stop = (path.index(tree[0][-1]) for tree in (g1, g2))
    for u in path[begin + 3 : stop - 2]:
        early = BOARD["tree"](u, blocked, ids)
        if early and path.count(u) == 1 and mesh.stock[ids[u]] == 1:
            break
    else:
        raise ValueError("No earlier selector with an independent feed")
    stock, hand, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stock[ids[u]] = 0
    for branch in early:
        for child, parent in zip(branch, branch[1:]):
            stock[ids[child]] = 1
            hand[ids[child]] = BOARD["peers"](child).index(parent)
    for leaf, limb, stem, _ in filt:
        stock[ids[limb]] = stock[ids[stem]] = 0
    for tree, inks in zip(
        (src, g1, early, g2, filt, end),
        (
            (1, 0, 0, 0),
            BOARD["PALETTES"][0],
            BOARD["PALETTES"][1],
            BOARD["PALETTES"][1],
            (FILTERS | HELD)[setting],
            BOARD["PALETTES"][1],
        ),
        strict=True,
    ):
        for branch, ink in zip(tree, inks, strict=True):
            mask[ids[branch[0]]] = ink
    quiet = LAB["SP"]["Settlement"](
        replace(mesh, stock=stock, hand=hand, mask=mask)
    ).advance()
    assert quiet.settled and not len(quiet.tape)
    funds = [ids[branch[0]] for branch in src]
    parent = LAB["reserve"](quiet, funds)
    cut = path.index(trigger)
    LAB["admit"](parent, funds, limit=cut + 3 + funds[0] % 2)
    assert parent.credit[ids[trigger]] == 1 and parent.debit[ids[trigger]] == 0
    assert np.flatnonzero(parent.stock[:-1] > 1).tolist() == [ids[trigger]]
    # Match every local science word from the original singleton launch to the cut.
    prefix = {}
    for a, b in zip(path[:cut], path[1 : cut + 1], strict=True):
        prefix.setdefault(a, []).append(8 + BOARD["peers"](a).index(b))
        prefix.setdefault(b, []).append(
            11 + mesh.priority[ids[b]].tolist().index(ids[a])
        )
    for site, words in prefix.items():
        raw = parent.words(ids[site]).tolist()
        assert raw[int(site == path[0]) :] == words
    return parent, ids, (g1, early, g2, filt, end), trigger, first


def pages(bank, i, names):
    result = {}
    for kind, word in zip(PAIRS, bank.page[i], strict=True):
        if word:
            date, author = divmod(int(word), 1 << 32)
            result[str(kind)] = [names[author - 1], date]
    return result


def local(bank, i, names):
    return dict(
        words=bank.words(i).tobytes().hex(),
        pages=pages(bank, i, names),
        known=bank.known[i].tolist(),
        marks=int(bank.mask[i]),
        stock=int(bank.stock[i]),
        door=int(bank.hand[i]),
    )


def one(opening, sense, first_bit, third_at, dark=False, after_receipt=None):
    parent, ids, trees, trigger, first = opening
    path = BOARD["flight"](sense)
    names = {i: u for u, i in ids.items()}
    b = N["fork"](parent)
    chosen = [
        first_bit,
        6 - first_bit if third_at == "early" else 0,
        6 - first_bit if third_at == "late" else 0,
    ]
    funds = [
        tree[palette.index(ink)][0]
        for tree, palette, ink in zip(
            trees[:3],
            (BOARD["PALETTES"][0], *[BOARD["PALETTES"][1]] * 2),
            chosen,
            strict=True,
        )
    ]
    funds.extend(branch[0] for branch in trees[3])
    funds.append(trees[4][2][0])
    for u in funds:
        b.stock[ids[u]] += 1
    if dark:
        b.stock[ids[trigger]] -= 1
        b.stock[b.a.sink] += 1
    total = int(b.stock.sum())
    filt = trees[3][0][-1]
    f = ids[filt]
    previous = parent.credit + parent.debit
    view = N["View"](*(getattr(b, k).ctypes.data for k in N["FIELDS"]))
    filter_receipts = []
    for _ in range(110):
        old = int(b.credit[f])
        err = N["native"]().advance(
            ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
        )
        if err:
            raise RuntimeError(f"Service error {err}")
        if b.credit[f] > old:
            assert b.credit[f] == old + 1
            filter_receipts.append(local(b, f, names))
        if b.settled:
            break
    assert b.settled and b.stock.sum() == total and b.stock.min() >= 0
    books = ORIG["delta"](b, previous, names)
    row = dict(
        funds=funds,
        books=books,
        filter=filter_receipts,
        first=local(b, ids[first], names),
        x=local(b, ids[X], names),
    )
    if dark:
        assert b.credit[ids[X]] == 0
        return row
    assert b.stock[ids[X]] == 1 and b.hand[ids[X]] == 0
    charge = run_path(str(HERE.parent / "charge.py"))
    row["workers"] = {
        str(u): [int(b.stock[ids[u]]), int(b.hand[ids[u]])] for u in charge["WORKERS"]
    }
    restored = N["fork"](b)
    row["work"] = ORIG["meter"](restored, ids, names, (1, 1))
    # A purchased issue is distinct from a spontaneous second flight.
    rx = BOARD["peers"](X)[0]
    assert rx == 32676876 and rx not in path[path.index(trigger) :]
    pre = b.credit + b.debit
    row["receiver_before"] = local(b, ids[rx], names)
    actions = np.asarray([-ids[X] - 1, 1, ids[X]], dtype=np.int32)
    assert (
        N["native"]().mounted(
            ctypes.byref(view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            actions.ctypes.data,
            len(actions),
        )
        == 0
    )
    row["onward"] = ORIG["delta"](b, pre, names)
    row["receiver"] = local(b, ids[rx], names)
    if after_receipt is not None:
        row["report"] = after_receipt(b, ids, names)
    return row


def campaign(width, sense, settings):
    rows = {}
    for setting in settings:
        opening = prepare(width, sense, setting)
        for bit in (2, 4):
            for spot in ("early", "late"):
                rows[f"{setting}/{bit}/{spot}"] = one(opening, sense, bit, spot)
        rows[f"{setting}/dark"] = one(opening, sense, 2, "early", dark=True)
    parent, ids, trees, trigger, first = opening
    names = {i: u for u, i in ids.items()}
    used = {
        u
        for row in rows.values()
        for book in [row["books"], row.get("onward", {}), *row.get("work", ())]
        for u in map(int, book)
    }
    chart = {
        str(u): [
            [names.get(int(v)) for v in arr[ids[u]]]
            for arr in (parent.near, parent.priority)
        ]
        for u in used
    }
    return dict(rows=rows, trees=trees, trigger=trigger, first=first, chart=chart)


def capture(settings, filename, record):
    data = {}
    for sense in (-1, 1):
        a = campaign(3, sense, settings)
        b = campaign(4, sense, settings)
        assert all(a[k] == b[k] for k in ("rows", "trees", "trigger", "first"))
        data[str(sense)] = b
        print(f"{filename}: both widths agree for circulation {sense}", flush=True)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / filename
    if record and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    capture(FILTERS, "books.json.gz", bool(sys.argv[1:]))
    capture(HELD, "singleton.json.gz", bool(sys.argv[1:]))
