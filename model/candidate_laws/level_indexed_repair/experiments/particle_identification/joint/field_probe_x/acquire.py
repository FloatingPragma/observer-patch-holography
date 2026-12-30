"""Deliver the two already priced branch orders to the real 1940-flight catcher."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
OPT = PI / "energy/rest_pair/optical_x"
WORK = run_path(str(OPT / "capture.py"))
ASSAY = run_path(str(OPT / "two_analysers/acquire.py"))
SIGNED = run_path(str(OPT / "two_analysers/charge.py"))
FORK = ASSAY["NATIVE"]["fork"]
NATIVE = ASSAY["NATIVE"]
LAB = WORK["LAB"]
RING = (32670721, 33358336, 33363969, 33360896, 32674305, 32676864)
S, INNER, A, B, C, T = RING
BRIDGE = (
    B,
    33360903,
    33360900,
    33363971,
    33363974,
    33363973,
    33358338,
    33358343,
    33358340,
    32670723,
    32670744,
    32670751,
    32670748,
    32670739,
    32676876,
    32676889,
)
X = BRIDGE[-1]
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def preparation(width, sense, marks):
    ref, ids, launch = WORK["mounted"](width, sense, "flight", X)
    mesh, old_ids, start = WORK["OPT"]["DRIVE"]["mount"](
        width, sense, "flight", "V-first"
    )
    assert old_ids == ids
    stock, hand, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()

    def aim(u, v):
        hand[ids[u]] = LAB["peers"](u).index(v)

    aim(WORK["A"], X)
    for path in WORK["PATHS"]:
        for u, v in zip(path, path[1:]):
            aim(u, v)
    for u in (*WORK["LEFT"][1:3], *WORK["RIGHT"][1:3], WORK["K"], WORK["PILOT"]):
        stock[ids[u]] = 1
    for u in (*WORK["SPARE"], WORK["B"], WORK["M"], WORK["W"]):
        stock[ids[u]] = 0
    for u, v in zip(RING, (INNER, A, B, A, B, C), strict=True):
        aim(u, v)
        stock[ids[u]] = int(u != A)
    for u, v in zip(BRIDGE[1:], BRIDGE[2:]):
        aim(u, v)
        stock[ids[u]] = 1
    for u, bit in zip((A, INNER, C), marks, strict=True):
        mask[ids[u]] = bit
    quiet = LAB["SP"]["Settlement"](
        replace(mesh, stock=stock, hand=hand, mask=mask)
    ).advance()
    bank, pages = WORK["travel"](quiet, ids, start)
    assert pages == LAB["book"](ref) and bank.stock[ids[X]] == 1
    assert not set(pages).intersection(set(RING) | set(BRIDGE[:-1]))
    return bank, ids, launch


def run(bank, ids, order, spot):
    names = {i: u for u, i in ids.items()}
    chart = {}
    prefixes = {}
    events = []

    def local(b, u):
        i = ids[u]
        return [int(b.stock[i]), int(b.hand[i]), int(b.debit[i]), int(b.credit[i])]

    def inventory(b):
        return {u: local(b, u)[:2] for u in SIGNED["WORKERS"]}

    def observe(b, u):
        i = ids[u]
        pages = {}
        for pair, stamp in zip(PAIRS, b.page[i], strict=True):
            if stamp:
                ordinal, site = divmod(int(stamp), 1 << 32)
                pages[pair] = [names[site - 1], ordinal]
        return [int(b.mask[i]), pages]

    def issue(b, u):
        i = ids[u]
        old = local(b, u)
        v = names[int(b.near[i, old[1]])]
        for node in (u, v):
            j = ids[node]
            chart[node] = [
                [names.get(int(k)) for k in arr[j]] for arr in (b.near, b.priority)
            ]
        control = NATIVE["View"](*(getattr(b, f).ctypes.data for f in NATIVE["FIELDS"]))
        act = np.array([i], dtype=np.int32)
        status = NATIVE["native"]().mounted(
            ctypes.byref(control),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            act.ctypes.data,
            1,
        )
        if status == 8:
            assert old[0] <= 1 and old == local(b, u)
            return None
        assert status == 0 and old[0] > 1
        return [
            u,
            v,
            int(b.words(i)[-1]),
            int(b.words(ids[v])[-1]),
            int(b.debit[i]),
            int(b.credit[ids[v]]),
        ]

    def panel(b, u):
        cp = FORK(b)
        result = []
        for _ in range(3):
            bids = 0
            while not (t := issue(cp, u)):
                cp.stock[ids[u]] += 1
                bids += 1
            result.append([bids, t])
        return result

    def spend(u, v, grant=0):
        bank.stock[ids[u]] += grant
        t = issue(bank, u)
        assert t and t[1] == v
        events.append([grant, t])

    def remove(b, u, n):
        assert b.stock[ids[u]] >= n
        b.stock[ids[u]] -= n
        b.stock[b.a.sink] += n

    optical = inventory(bank)
    assert SIGNED["check"](optical) == -3
    for slot, side in enumerate(order, 1):
        route = (S, INNER, A) if side == "p" else (T, C, B, A)
        for j, (u, v) in enumerate(zip(route, route[1:])):
            spend(u, v, int(j == 0))
        prefixes[slot] = {u: panel(bank, u) for u in (A, B)}
    # B previously paid A once on the negative loading route. Buy B's next
    # job so that the branch-sensitive science payment can enter the bridge.
    spend(B, C, 1)
    assert local(bank, C)[:2] == [2, 0]
    remove(bank, C, 2)
    before = [observe(bank, u) for u in (A, B, X)]
    for u, v in zip((A, *BRIDGE[:-2]), BRIDGE[:-1], strict=True):
        spend(u, v)
    j = BRIDGE[-2]
    vacant = FORK(bank)
    target_original = local(bank, X)
    assert target_original[0] == 1
    returns = {"optical": issue(FORK(bank), X)}
    remove(vacant, X, 1)
    returns["dark"] = issue(FORK(vacant), X)
    vacant_ticket = issue(vacant, j)
    spend(j, X)
    assert vacant_ticket == events[-1][1]
    returns["probe"] = issue(FORK(vacant), X)
    sample = observe(bank, X)
    assert local(bank, X)[0] == 2
    combined = FORK(bank)
    # Physically challenge X immediately after the second arrival.
    hit = issue(combined, X)
    assert hit and hit[1] == BRIDGE[-2] and not issue(combined, X)
    returns["joint"] = hit
    assert all(returns[k] is None for k in ("optical", "dark", "probe"))
    witness = WORK["A"]
    before_report = observe(combined, witness)
    combined.stock[ids[X]] += 1
    report = issue(combined, X)
    assert report[1] == witness
    after_report = observe(combined, witness)
    assert before_report == [0, {}] and after_report == sample
    assigned = {}
    for retained in (0, 1):
        cp = FORK(vacant)
        if not retained:
            remove(cp, X, 1)
        states = inventory(cp)
        if retained:
            assert SIGNED["check"](states) == -3
            if spot:
                SIGNED["check_native"](cp, ids)
        offers = {}
        for a, x in WORK["menus"](1, retained):
            c = FORK(cp)
            words = ASSAY["meter"](c, ids, names, (a, x))
            offers[f"{a}/{x}"] = dict(words=words, lane=int(c.progress[0] % 2))
        assigned[retained] = dict(states=states, offers=offers)
    return dict(
        order=order,
        chart=chart,
        branch=prefixes,
        optical=optical,
        events=events,
        before=before,
        sample=sample,
        hit=hit,
        returns=returns,
        report=[before_report, report, after_report],
        probes=assigned,
        lane=int(bank.progress[0] % 2),
        target_original=target_original,
        vacant_ticket=vacant_ticket,
    )


def main():
    records = {}
    for sense in (-1, 1):
        for marks in ((1, 2, 4), (1, 4, 2), (0, 0, 0)):
            copies = []
            for width in (3, 4):
                bank, ids, launch = preparation(width, sense, marks)
                panels = {
                    s: run(
                        FORK(bank),
                        ids,
                        s,
                        width == 3 and sense == 1 and marks == (1, 2, 4),
                    )
                    for s in ("pn", "np")
                }
                copies.append(dict(launch=launch, panels=panels))
            assert copies[0] == copies[1]
            records[f"{sense}/" + "".join(map(str, marks))] = copies[0]
            print(sense, marks, "agreed", flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
