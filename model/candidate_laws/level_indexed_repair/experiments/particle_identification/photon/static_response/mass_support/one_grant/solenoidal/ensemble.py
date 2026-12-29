"""Four balanced pulses per arm, with the last contact on a common appointment."""

import numpy as np
from dataclasses import replace
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ARMS = ((80, 56, 317, 296), (118, 206, 144, 269))
LENGTHS = ((7, 6, 1, 1), (8, 3, 3, 1))


def acquire(mesh, hand, loc, chart, S, service, assay, delta, pay):
    roots = run_path(str(HERE.parent / "read.py"))["roots"]()

    def full_price(b):
        u = loc[8]
        a = S.reserve(b, {u: 3})
        before = a.credit + a.debit
        offers = []
        for _ in range(3):
            status = pay(a, 8)
            assert status in (0, 8)
            offers.append(status)
            if status == 8:
                S.advance_reserved(a, {u: 1}, limit=0)
                assert pay(a, 8) == 0
        return offers, delta(a, before)

    def read(b):
        result = []
        for n in range(4):
            a = S.reserve(b, {loc[2]: n})
            if n:
                S.advance_reserved(a, {loc[2]: n}, limit=0)
            prev = a.credit + a.debit
            assert all(pay(a, 2) == 0 for _ in range(n))
            result.append([delta(a, prev), full_price(a)])
        return result

    arms = []
    for enrolled, durations in zip(ARMS, LENGTHS, strict=True):
        shots = []
        for j, length in zip(enrolled, durations, strict=True):
            for i, h in enumerate(roots[j]):
                hand[loc[i]] = (chart[i][0].index((i - 1) % 6) + h) % 3
            cold = S.Settlement(replace(mesh, hand=hand.copy())).advance()
            b = S.reserve(cold, {loc[12]: 48, loc[0]: 1})
            S.advance_reserved(b, {loc[12]: 48}, limit=0)
            while not b.credit[loc[6]]:
                assert pay(b, 12) == 0
            early = [assay(b, i) for i in range(6)]
            opening_query = read(b)
            for step in range(13):
                if step == 13 - length:
                    S.advance_reserved(b, {loc[0]: 1}, limit=0)
                if step == 12:
                    pending = [assay(b, i) for i in range(6)]
                    pending_words = delta(b, np.zeros_like(b.credit))
                if step >= 13 - length:
                    (u,) = np.flatnonzero(b.stock[loc[:6]] > 1)
                    assert pay(b, int(u)) == 0
                assert service["mounted"](b, [loc[12]] * 3) == 0
            assert service["mounted"](b, [loc[12]] * (48 - int(b.debit[loc[12]]))) == 0
            assert not b.remaining
            shots.append(
                dict(
                    opening=j,
                    admit_tick=14 - length,
                    before=early,
                    pending=pending,
                    pending_words=pending_words,
                    closing=delta(b, np.zeros_like(b.credit)),
                    after=[assay(b, i) for i in range(6)],
                    opening_query=opening_query,
                    closing_query=read(b),
                )
            )
        arms.append(shots)
    return arms
