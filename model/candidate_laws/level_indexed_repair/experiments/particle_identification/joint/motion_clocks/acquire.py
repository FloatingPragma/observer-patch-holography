"""Date two physical X→D emissions at two listeners with a separate common clock."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
LAB = runpy.run_path(str(PI / "joint/recurring_charge/acquire.py"))
SPHERE = LAB["sphere"]
RING = (32670721, 33358336, 33363969, 33360896, 32674305, 32676864)
D, HL, LEFT, P, RIGHT, HR = RING


def rim(u):
    (v,) = set(SPHERE.chart(u)) - set(RING)
    return v


X, CLOCK = rim(D), rim(P)
K1, K2 = sorted(set(SPHERE.chart(X)) - {D})
PARK = 32676893
MARKS = ((1, 2, 4), (8, 2, 16), (0, 0, 0))
TICKS = 12


def take(bare, ids, roster, slow, bits, science):
    hand = np.zeros_like(bare.a.hand)
    marks = np.zeros_like(bare.a.mask)
    stock = np.zeros_like(bare.a.stock)
    for j in (D, HL, HR, P, CLOCK, X, K1, K2):
        stock[ids[j]] = 1
    for u, v in (
        (X, D),
        (D, HL),
        (HL, LEFT),
        (HR, RIGHT),
        (CLOCK, P),
        (P, LEFT),
        (K1, X),
        (K2, X),
    ):
        hand[ids[u]] = SPHERE.chart(u).index(v)
    for u, bit in zip((X, K1, K2), bits, strict=True):
        marks[ids[u]] = bit
    cold = SPHERE.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=marks)
    ).advance()
    assert cold.settled and not LAB["counts"](cold).any()
    funds = [K1, K2] + [X, D] * 6 + [CLOCK, P] * (3 * TICKS)
    for j, flag in zip((HL, HR), slow, strict=True):
        funds += [j] * (2 - flag) + [PARK] * flag
    funded = [ids[j] for j in funds]
    bank = SPHERE.reserve(cold, funded + [ids[HL], ids[HR]])
    SPHERE.advance_reserved(bank, funded, limit=0)

    def pay(u, n):
        return [int(LAB["mounted"](bank, [ids[u]])) for _ in range(n)]

    early, late = [], []
    stamps = []
    for tick in range(1, TICKS + 1):
        assert pay(CLOCK, 3) == pay(P, 3) == [0, 0, 0]
        if science and tick in (2, 5):
            assert pay(K1 if tick == 2 else K2, 1) == [0]
            before = int(bank.sent[ids[X], hand[ids[X]]])
            assert pay(X, 3) == pay(D, 3) == [0, 0, 0]
            assert bank.sent[ids[X], hand[ids[X]]] == before + 1
            stamps.append([int(bank.credit[ids[X]]), int(bank.credit[ids[D]])])
            if tick == 2:
                assert pay(HL, 1) == pay(HR, 1) == [0]
            else:
                early = [pay(j, 3) for j in (HL, HR)]
        if tick == 9:
            SPHERE.advance_reserved(bank, [ids[HL], ids[HR]], limit=0)
            if science:
                late = [pay(j, 1) for j in (HL, HR)]
    tapes = LAB["delta"](bank, LAB["counts"](cold))
    return dict(words=tapes, early=early, late=late, emission_cuts=stamps)


def run(width):
    active = {*RING, X, CLOCK, K1, K2, PARK}
    assert len(active) == 11
    rosters = []
    arms = []
    for priority in (0, 1):
        bare, ids, roster = LAB["apparatus"](width, priority, False, active)
        for j in active:
            for i, v in enumerate(SPHERE.chart(j)):
                assert not SPHERE.drain(v // 2) and bare.near[ids[j], i] == ids[v]
        assert PARK not in set().union(*(SPHERE.chart(j) for j in active - {PARK}))
        rosters.append(roster)
        trials = []
        for flags in ((0, 0), (1, 0), (0, 1), (1, 1)):
            for i, bits in enumerate(MARKS):
                trials.append(
                    dict(
                        slow=flags,
                        bits=bits,
                        science=True,
                        data=take(bare, ids, roster, flags, bits, True),
                    )
                )
            trials.append(
                dict(
                    slow=flags,
                    bits=MARKS[0],
                    science=False,
                    data=take(bare, ids, roster, flags, MARKS[0], False),
                )
            )
        arms.append(trials)
    return dict(
        rosters=rosters,
        arms=arms,
        ring=RING,
        source=X,
        clock=CLOCK,
        authors=[K1, K2],
        park=PARK,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates the missing archive.")
    d = run(5)
    assert d == run(9)
    raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as o:
            o.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("32 exposures match both physical collars.")
