"""Acquire the ordered paid inputs, U's task prices, and T's retained first-copy pages."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "acquire.py"))
physical, chart = prior["physical"], prior["chart"]
from engine import FIELDS, View, native  # noqa: E402

PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def payment(bank, index):
    actor = ctypes.c_int32(index)
    view = View(*(getattr(bank, key).ctypes.data for key in FIELDS))
    return native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        ctypes.byref(actor),
        1,
    )


def cards(bank, index, names):
    found = {}
    for pair, raw in zip(PAIRS, bank.page[index], strict=True):
        packed = int(raw)
        if packed:
            found[str(pair)] = [names[(packed & 0xFFFFFFFF) - 1], packed >> 32]
    return found


def prices(bank, u, ids):
    i = ids[u]
    held = physical.reserve(bank, {i: 4})
    cost = 0
    findings = []
    while len(findings) < 3 or findings[-3][0] == 0:
        paid = payment(held, i)
        if paid == 8:
            assert cost < 4
            physical.advance_reserved(held, [i], limit=0)
            cost += 1
            continue
        assert paid == 0
        word = int(held.words(i)[-1])
        target = chart(u)[word % 8]
        receipt = int(held.words(ids[target])[-1])
        assert (
            word >> 3 == receipt >> 3
            and held.priority[ids[target], receipt % 8 - 3] == i
        )
        findings.append(
            [
                cost,
                target,
                int(held.credit[i]),
                int(held.credit[ids[target]]),
                word,
                receipt,
            ]
        )
    return findings


def exposure(mesh, ids, names, group, rest, mode, order, marking, roster):
    s, u, t, b, w, z, p, r, y, end = group
    (x,) = set(chart(u)) - {s, t}
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    mask = np.zeros_like(mesh.mask)
    for v in (u, b, w, z, p, r, y):
        stock[ids[v]] = 1
    stock[ids[s]] = rest
    for v, target in (
        (s, u),
        (u, s),
        (t, b),
        (b, t),
        (w, end),
        (z, p),
        (p, r),
        (r, y),
        (y, b),
        (x, u),
    ):
        hand[ids[v]] = (chart(v).index(target) + int(v == s) - int(v == x)) % 3
    bits = {
        "live": (1, 2, 4, 8),
        "swap": (1, 4, 2, 8),
        "no-U": (0, 2, 4, 8),
        "quiet": (0, 0, 0, 8),
    }[marking]
    for v, bit in zip((u, s, x, t), bits):
        mask[ids[v]] = bit
    bank = physical.Settlement(
        replace(mesh, stock=stock, hand=hand, mask=mask)
    ).advance()
    a, d = prior["DOSES"][mode]
    grants = [ids[s]] * a + [ids[x]] * d
    bank = physical.reserve(bank, grants)
    physical.advance_reserved(bank, grants, limit=0)
    frames, stops, statuses = [], {}, []

    def record(before):
        entries = {}
        for j in map(int, np.flatnonzero(before != bank.credit + bank.debit)):
            v = names[j]
            doors = chart(v)
            payers = tuple(names[int(k)] for k in bank.priority[j] if k >= 0)
            assert set(payers) == {p for p in doors if not physical.drain(p // 2)}
            assert roster.setdefault(v, (doors, payers)) == (doors, payers)
            for op in bank.words(j)[int(before[j]) :]:
                if int(op) % 8 < 3:
                    assert bank.near[j, int(op) % 8] == ids[doors[int(op) % 8]]
            entries[v] = bank.words(j)[int(before[j]) :].tobytes().hex()
        if entries:
            frames.append(entries)
        for label, v, credit in (("U", u, 2), ("T", t, 1)):
            if label not in stops and bank.credit[ids[v]] == credit:
                row = dict(
                    frame=len(frames),
                    pages=cards(bank, ids[v], names),
                    words=bank.words(ids[v]).tobytes().hex(),
                    mask=int(bank.mask[ids[v]]),
                )
                if label == "U":
                    row["prices"] = prices(bank, u, ids)
                stops[label] = row

    first_requests = {"SX": [s] * 3 + [x] * 2, "XS": [x] * 2 + [s] * 3, "free": []}
    for v in first_requests[order]:
        before = bank.credit + bank.debit
        status = payment(bank, ids[v])
        assert status in (0, 8)
        statuses.append(status)
        record(before)
    while not bank.settled:
        before = bank.credit + bank.debit
        bank.advance(limit=1)
        record(before)
    return dict(frames=frames, stops=stops, statuses=statuses)


def run(width, free):
    groups = list(prior["prior"]["guides"]())
    rosters = [{}, {}]
    cases = {}
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = prior["prior"]["assemble"](width, priority, False)
        names = {i: u for u, i in ids.items()}
        for i, group in enumerate(groups):
            for rest in (0, 1):
                for order in ("free",) if free else ("SX", "XS"):
                    for mode in prior["DOSES"] if i == 0 and not free else ["both"]:
                        for marking in (
                            ("live", "swap", "no-U", "quiet")
                            if mode == "both" and not free
                            else ("live",)
                        ):
                            key = f"{i}/{priority}/{rest}/{mode}/{order}/{marking}"
                            cases[key] = exposure(
                                mesh,
                                ids,
                                names,
                                group,
                                rest,
                                mode,
                                order,
                                marking,
                                roster,
                            )
    return dict(guides=groups, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--free"}:
        raise SystemExit("Enable assertions; --record saves a missing archive.")
    free = "--free" in sys.argv
    data = run(4, free)
    assert data == run(7, free)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("free-books.json.gz" if free else "books.json.gz")
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"{len(data['cases'])} ordinary and held exposures agree on both collars.")
