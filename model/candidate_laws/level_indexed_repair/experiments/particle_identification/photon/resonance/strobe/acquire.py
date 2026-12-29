"""Exercise the native permanent-pair strobe on an ordinary passive receiving station."""

import copy
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
LAB = runpy.run_path(str(PI / "photon/resonance/acquire.py"))
reserve, admit, permit = (LAB[k] for k in ("reserve", "advance_reserved", "permit"))
peers, Settlement = LAB["peers"], LAB["Settlement"]
D, R, S, RM, SM, V, W = (160, 167, 417, 162, 422, 1601, 1606)
GRID = {"six": (6, 12, 18, 40), "thirteen": (13, 26, 39, 40)}


def physical(bank, u):
    return int(2 * bank.a.names[u // 2] + u % 2)


def setup(radius, seed, masks):
    cold, addr = LAB["prepare"](radius, seed)
    a = cold.a
    i = addr(W)
    perm = np.arange(a.sink + 1, dtype=np.int32)
    perm[[0, 1, i, i + 1]] = (i, i + 1, 0, 1)
    names = a.names.copy()
    names[0], names[i // 2] = names[i // 2], names[0]
    p = a.priority[perm]
    hand = a.hand[perm].copy()

    def ix(u):
        return int(perm[addr(u)])

    for u, v in ((RM, R), (SM, S), (V, W), (W, V)):
        hand[ix(u)] = peers(u).index(v)
    mask = np.zeros_like(a.mask)
    if masks != "none":
        mask[ix(V)] = 4
        mask[ix(RM)] = 1 if masks not in ("without_ref",) else 0
        mask[ix(SM)] = 2 if masks not in ("without_science",) else 0
    b = Settlement(
        replace(
            a,
            names=names,
            near=perm[a.near[perm]],
            priority=np.where(p < 0, -1, perm[p]),
            stock=a.stock[perm],
            hand=hand,
            active=a.active[perm],
            mask=mask,
            bea=ix(V),
            sources=[int(perm[k]) for k in a.sources],
        )
    ).advance()
    assert b.settled
    assert ix(W) == 0
    assert b.debit[ix(V)] == b.credit[ix(V)] == b.credit[ix(W)] == b.debit[ix(W)] == 0
    # Prove reindexing, guard and marker placements preserve every flight ticket.
    capture = LAB["BENCH"]["words"](b)
    assert capture == LAB["BENCH"]["words"](cold)
    assert all(w < 8 for tape in capture.values() for w in bytes.fromhex(tape))
    if seed == "flight":
        old = json.loads(
            gzip.decompress(
                (PI / "photon/angular_aperture/work/books.json.gz").read_bytes()
            )
        )
        assert capture == old["cases"]["flight/2/1/2/0"]["capture"]
    funds = {ix(R): 120, ix(S): 12, ix(RM): 2, ix(SM): 2, ix(V): 4, ix(W): 3}
    b = reserve(b, funds)
    admit(b, {k: n for k, n in funds.items() if k not in (ix(V), ix(W))}, limit=0)
    return b, ix, capture


def stamp(b, z):
    z = int(z)
    return [physical(b, (z & 0xFFFFFFFF) - 1), z >> 32] if z else None


@cache
def base(radius, seed, masks):
    return setup(radius, seed, masks)


def shot(radius, seed, masks, tau, schedule, inspect=False):
    start, ix, capture = base(radius, seed, masks)
    b = copy.deepcopy(start)

    def pay(u, n=1):
        permit(b, [ix(u)] * n)

    def count(u):
        return int(b.credit[ix(u)])

    def sample(u):
        return [count(u), int(b.debit[ix(u)]), int(b.stock[ix(u)]), int(b.hand[ix(u)])]

    def discharge():
        n = int(b.stock[ix(D)]) - 1
        if n > 0:
            pay(D, n)
        assert b.stock[ix(D)] <= 1

    def arming():
        pay(RM)
        pay(SM)

    if tau == 0:
        arming()
    for n in range(1, 41):
        pay(R, 3)
        discharge()
        if n in schedule:
            pay(S, 3)
            discharge()
        if tau == n:
            arming()
    if inspect:
        return b
    terminal = {u: sample(u) for u in (D, V, W)}
    low_d = [int(w) & 7 for w in b.words(ix(D))]
    assert count(W) == 0
    assert not b.page[ix(W)].any()
    assert peers(V)[int(b.hand[ix(V)])] == W
    pay(V)
    delivered = stamp(b, b.page[ix(W), 0])
    assert count(W) == 1 and peers(W)[int(b.hand[ix(W)])] == V
    pay(W)
    assert stamp(b, b.offer[0]) == delivered
    pay(V, 3)
    confirmed = int(b.ack[0])
    assert confirmed == (2 if delivered else 0)
    return dict(
        capture=capture,
        books=LAB["BENCH"]["words"](b),
        target=stamp(b, b.page[ix(D), 0]),
        delivered=delivered,
        ack=confirmed,
        terminal=terminal,
        lastTargetReceipt=next(w for w in reversed(low_d) if w >= 3),
        receiver=b.words(ix(W)).tobytes().hex(),
        relay=b.words(ix(V)).tobytes().hex(),
        targetBook=b.words(ix(D)).tobytes().hex(),
        sides={u: list(peers(u)) for u in (D, R, S, RM, SM, V, W)},
        priority={
            u: [physical(b, v) for v in b.priority[ix(u)]]
            for u in (D, R, S, RM, SM, V, W)
        },
        front=b.front[0, : count(W)].tolist(),
    )


def run():
    cases = {}
    for seed, masks, offsets in (
        ("flight", "both", range(40)),
        ("replacement", "both", (4, 7, 14, 38)),
        ("flight", "none", (4, 14)),
        ("flight", "without_ref", (4,)),
        ("flight", "without_science", (4,)),
    ):
        for t in offsets:
            for key, s in GRID.items():
                name = f"{seed}/{masks}/{t}/{key}"
                a = shot(15, seed, masks, t, s)
                assert a == shot(16, seed, masks, t, s)
                cases[name] = a
    for t in (4, 14):
        no_science = shot(15, "flight", "both", t, ())
        assert no_science == shot(16, "flight", "both", t, ())
        assert no_science["delivered"] is None
        cases[f"flight/both/{t}/off"] = no_science
    for t in range(40):
        s = (8, 12, 19, 40)
        a = shot(15, "flight", "both", t, s)
        assert a == shot(16, "flight", "both", t, s)
        cases[f"flight/both/{t}/irregular"] = a
    # Native transition-relevant arrays match exactly. Journals remain distinct.
    for radius in (15, 16):
        a, b = (shot(radius, "flight", "none", 4, s, True) for s in GRID.values())
        for key in (*LAB["FIELDS"], "progress"):
            if key != "tape":
                assert np.array_equal(getattr(a, key), getattr(b, key)), key
        assert not np.array_equal(a.tape, b.tape)
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = run()
    path = HERE / "books.json.gz"
    packed = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(packed, mtime=0))
    assert gzip.decompress(path.read_bytes()) == packed
    print(len(rows), "native exposures reproduced on both physical collars")
