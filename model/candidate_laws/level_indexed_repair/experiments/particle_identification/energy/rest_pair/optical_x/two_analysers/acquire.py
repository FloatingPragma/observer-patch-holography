"""Read both analyzers and the restored job after the same native flight."""

import ctypes
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BOARD = run_path(str(HERE / "board.py"))
R = BOARD["REST"]
LAB = R["LAB"]
NATIVE = run_path(str(HERE.parent / "common_radar/acquire.py"))
X = R["X"]
SETTINGS = (0, *BOARD["SETTINGS"])


def delta(bank, previous, names):
    return {
        str(names[i]): bank.words(int(i))[previous[i] :].tobytes().hex()
        for i in np.flatnonzero(bank.credit + bank.debit != previous)
    }


def service(bank, ids, grants):
    for u in grants:
        bank.stock[ids[u]] += 1
    total = int(bank.stock.sum())
    if grants:
        bank.progress[1] = 0
    view = NATIVE["View"](*(getattr(bank, k).ctypes.data for k in NATIVE["FIELDS"]))
    if NATIVE["native"]().advance(
        ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, -1
    ):
        raise RuntimeError("Native cost or journal bound exceeded")
    assert bank.settled and bank.stock.sum() == total and bank.stock.min() >= 0


def colours(pair):
    return [k for k in (1, 2, 4, 8) if pair & k] if pair else [0, 0]


def meter(bank, ids, names, bids):
    bill = []
    for funds in (
        [R["A"]] * bids[0],
        [X] * bids[1],
        [R["PILOT"]],
        [R["M"]],
        [R["K"]],
        [R["B"], R["M"]],
    ):
        before = bank.credit + bank.debit
        service(bank, ids, funds)
        bill.append(delta(bank, before, names))
    return bill


def prepare_source(width, sense, source, instrument=None):
    mesh, ids, src, gates, trigger, first = BOARD["board"](width, sense)
    if instrument is not None:
        mesh = instrument(mesh, ids)
    names = {i: u for u, i in ids.items()}
    path = BOARD["flight"](sense)
    cut = path.index(trigger)
    mask = mesh.mask.copy()
    for i, branch in enumerate(src):
        mask[ids[branch[0]]] = source & (1 << i)
    for j, branches in enumerate(gates):
        for colour, branch in zip(BOARD["PALETTES"][j % 2], branches, strict=True):
            mask[ids[branch[0]]] = colour
    quiet = LAB["SP"]["Settlement"](replace(mesh, mask=mask)).advance()
    assert quiet.settled and not len(quiet.tape)
    funds = [ids[branch[0]] for branch in src]
    parent = LAB["reserve"](quiet, funds)
    # Four simultaneous leaves pay three binary junctions before the science launch.
    LAB["admit"](parent, funds, limit=cut + 3 + (funds[0] % 2))
    assert parent.credit[ids[trigger]] == 1 and parent.debit[ids[trigger]] == 0
    assert np.flatnonzero(parent.stock[:-1] > 1).tolist() == [ids[trigger]]
    prefix = parent.credit + parent.debit
    # Check the ENTIRE original science prefix, plus the source preparation.
    expected = {}

    def record(u, v, ink):
        i, j = ids[u], ids[v]
        send = mesh.near[i].tolist().index(j)
        receive = 3 + mesh.priority[j].tolist().index(i)
        expected.setdefault(u, bytearray()).append(8 * ink + send)
        expected.setdefault(v, bytearray()).append(8 * ink + receive)

    for sites in ([b[0] for b in src], [src[0][1], src[2][1]], [src[0][2]]):
        # The binary junctions receive in their own inlet order on a common visit.
        events = []
        for u in sites:
            v = next(br[br.index(u) + 1] for br in src if u in br[:-1])
            colour = (
                int(mask[ids[u]])
                if u in [b[0] for b in src]
                else int(np.bitwise_or.reduce([mask[ids[b[0]]] for b in src if u in b]))
            )
            events.append((mesh.priority[ids[v]].tolist().index(ids[u]), u, v, colour))
        for _, u, v, ink in sorted(events):
            record(u, v, ink)
    for u, v in zip(path[:cut], path[1 : cut + 1], strict=True):
        record(u, v, source)
    assert set(expected) == {names[i] for i in np.flatnonzero(prefix)}
    assert all(parent.words(ids[u]).tobytes() == words for u, words in expected.items())
    return parent, ids, names, src, gates, trigger, first


def select(gates, p, q):
    return [
        branches[BOARD["PALETTES"][j % 2].index(ink)][0]
        for j, (ink, branches) in enumerate(zip(colours(p) + colours(q), gates, strict=True))
    ]


@cache
def reference_books():
    return json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))


def caught(width, sense, source, p, q, instrument=None):
    """Replay a physical deposit and verify the full original science and selector books."""
    parent, ids, names, _, gates, _, _ = prepare_source(width, sense, source, instrument)
    prefix = parent.credit + parent.debit
    bank = NATIVE["fork"](parent)
    service(bank, ids, select(gates, p, q))
    expected = reference_books()[f"{sense}/{source}"]["rows"][f"{p}/{q}"]["books"]
    assert delta(bank, prefix, names) == expected
    assert bank.stock[ids[X]] == 1 and bank.hand[ids[X]] == 0
    return bank, ids, names


def campaign(width, sense, source):
    parent, ids, names, src, gates, trigger, first = prepare_source(width, sense, source)
    mesh = parent.a
    prefix = parent.credit + parent.debit
    template = NATIVE["fork"](parent)
    # Reuse the reserved journal; the original prefix precedes every new index.
    from copy import copy

    mutable = (
        "stock",
        "hand",
        "mask",
        "sent",
        "credit",
        "debit",
        "page",
        "offer",
        "ack",
        "known",
        "front",
        "direct",
        "progress",
        "first",
    )
    bank = copy(template)
    for k in mutable:
        setattr(bank, k, getattr(template, k).copy())
    rows = {}
    signed_sites = R["OPT"]["SITES"]
    witness_sites = BOARD["LEVELS"]["load"](HERE.parent / "books.json.gz")[
        f"{sense}/flight"
    ]["first"]
    meter_sites = sorted(set(signed_sites) | set(map(int, witness_sites)))
    meter_start = None
    for p in SETTINGS:
        for q in SETTINGS:
            for k in mutable:
                np.copyto(getattr(bank, k), getattr(template, k))
            service(bank, ids, select(gates, p, q))
            books = delta(bank, prefix, names)
            assert (
                not bank.stock[mesh.sink]
                and bank.stock[ids[X]] == 1
                and bank.hand[ids[X]] == 0
            )
            reading = {
                str(u): [int(bank.stock[ids[u]]), int(bank.hand[ids[u]])]
                for u in meter_sites
            }
            if meter_start is None:
                meter_start = reading
            assert reading == meter_start and all(
                reading[u] == bill for u, bill in witness_sites.items()
            )
            if (width, sense, source, p, q) == (3, 1, 1, 3, 3):
                run_path(str(HERE / "charge.py"))["check_native"](bank, ids)
            row = dict(books=books)
            if (p, q) in ((0, 0), (3, 0), (3, 3), (3, 5), (3, 12)):
                row["work"] = meter(bank, ids, names, (1, 1))
            rows[f"{p}/{q}"] = row
    for k in mutable:
        np.copyto(getattr(bank, k), getattr(template, k))
    bank.stock[ids[trigger]] -= 1
    bank.stock[mesh.sink] += 1
    service(bank, ids, [g[0][0] for g in gates])
    dark = delta(bank, prefix, names)
    assert bank.credit[ids[X]] == parent.credit[ids[X]] == 0
    controls = {}
    for ap, xp, parked in ((1, 0, False), (0, 1, False), (1, 1, True), (1, 2, True)):
        for k in mutable:
            np.copyto(getattr(bank, k), getattr(template, k))
        service(bank, ids, [g[0][0] for g in gates])
        if parked:
            assert bank.stock[ids[X]] == 1
            bank.stock[ids[X]] -= 1
            bank.stock[mesh.sink] += 1
        controls[f"{ap}/{xp}/{int(parked)}"] = meter(bank, ids, names, (ap, xp))
    roster = set(
        u
        for row in rows.values()
        for words in [row["books"], *row.get("work", ())]
        for u in map(int, words)
    )
    roster.update(map(int, dark))
    roster.update(
        int(u) for stages in controls.values() for words in stages for u in words
    )
    chart = {
        str(u): [
            [names.get(int(v)) for v in mesh.near[ids[u]]],
            [names.get(int(v)) for v in mesh.priority[ids[u]]],
        ]
        for u in roster
    }
    return dict(
        rows=rows,
        src=src,
        gates=gates,
        trigger=trigger,
        first=first,
        chart=chart,
        meter_start=meter_start,
        dark=dark,
        controls=controls,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for sense in (-1, 1):
        for s in BOARD["SOURCES"]:
            small = campaign(3, sense, s)
            wide = campaign(4, sense, s)
            assert all(
                small[k] == wide[k] for k in ("rows", "dark", "controls", "meter_start")
            )
            assert all(
                small[k] == wide[k] for k in ("src", "gates", "trigger", "first")
            )
            data[f"{sense}/{s}"] = wide
            print(f"Both widths verified, circulation {sense}, source {s}", flush=True)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
