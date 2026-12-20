"""Recover the phase-cancelled turn from a controlled family of sealed signs."""

import json
import numpy as np
from flint import ctx, arb
from ....unison_reply import packet
from .. import clock, flip
from . import runs

PAD = 1e-9


def inspect(arm, g, q, rev):
    """Both endpoint reports on all 30 seams. Verify the path before using the sign."""
    i, t, h = arm
    if len(h) <= 36:
        raise ValueError("stop before release")
    pair, c, w = flip.diagram(i)
    np.testing.assert_array_equal(pair[[10, 15]], [[11, 16], [12, 13]])
    np.testing.assert_array_equal(t["lab"][0, [12, 13], 0], [13, 12])
    if rev:
        w[15] *= -1
    gains = flip.gains(i, t, pair)
    target = np.zeros_like(gains[:36])
    target[0] = q * w
    target[0, 0] = -1
    target[g - 1, 10] = -1
    np.testing.assert_array_equal(gains[:36], target)
    np.testing.assert_array_equal(np.flatnonzero(h[g - 1]), [11])
    np.testing.assert_array_equal(h[: g - 1, [11, 16]], 0)
    np.testing.assert_allclose(
        np.abs(t["lo"][:g] - t["hi"][:g]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-11
    )
    if i["initial_loads"][16] != 1 or i["initial_loads"][11] != 2:
        raise ValueError("traveller")
    return gains[0], c, t["close"][0], int(h[g - 1, 11])


def angle(initial, c, g):
    """Central transport prediction. No sign, uniform or meter enters."""
    electric = np.array([arb(int(f)) for f in initial], dtype=object)
    links = electric / 3
    for _ in range(2, g):
        v = links @ c
        force = np.array([(x / 3).sin() + (x / 2).sin() for x in v], dtype=object)
        electric = electric - c @ force * arb(12) / 25
        links += electric / 3
    return links[10]


def rate_sum(g, r):
    return (4 + (((g - 1) * r + 1) * arb.pi() / 6).cos()) / 5


def cover(gates, pad, bits=20):
    """Keep every dyadic cell in [0,2] whose images meet all the sum intervals."""
    scale = 2**bits
    found = []
    stack = [(0, 2 * scale)]
    while stack:
        a, b = stack.pop()
        r = arb((a + b) / (2 * scale), (b - a) / (2 * scale))
        for g, (lo, hi) in gates.items():
            image = rate_sum(g, r)
            if image < arb(lo) - 2 * arb(pad) or image > arb(hi) + 2 * arb(pad):
                break
        else:
            if b - a > 1:
                m = (a + b) // 2
                stack.extend([(m, b), (a, m)])
            elif found and found[-1][1] == a / scale:
                found[-1][1] = b / scale
            else:
                found.append([a / scale, b / scale])
    return found


def even(spans):
    """Outer interval for the polarity average less the neutral value."""
    a, b, c = [spans[q] for q in (-1, 0, 1)]
    return [(a[0] + c[0]) / 2 - b[1], (a[1] + c[1]) / 2 - b[0]]


def analyse(inbox, meta):
    records = iter(inbox)
    weights = {}
    brackets = {}
    observations = []
    for setting in runs.settings():
        g, q, rev, j = setting
        lo, hi = 0.0, 1.0
        for key, gate, source, reverse, phase, k in runs.cases(setting):
            name, arm = next(records)
            if key != name or meta[key]["uniform"] != (lo + hi) / 2:
                raise ValueError("bisection order")
            u = meta[key]["uniform"]
            gain, c, close, sign = inspect(arm, g, q, rev)
            if k == 1:
                p = angle(gain, c, g)
                prediction = clock.profile(g, p, j, arb(1))
            if (rev, q) in weights:
                np.testing.assert_array_equal(close, weights[rev, q])
            weights[rev, q] = close
            lo, hi = (u, hi) if sign == 1 else (lo, u)
        if not (prediction > arb(lo) + arb(PAD) and prediction < arb(hi) - arb(PAD)):
            raise ValueError("nominal probability outside measured bracket")
        brackets[setting] = (lo, hi)
        observations.append(
            dict(
                gate=g,
                q=q,
                reversed=rev,
                phase=j,
                lower=lo,
                upper=hi,
                predicted=float(prediction),
                angle=float(p),
            )
        )

    if next(records, None) is not None:
        raise ValueError("unexpected trial")

    def total(g, q, rev=True):
        z = brackets[g, q, rev, 0]
        p = brackets[g, q, rev, 2]
        return [z[0] + p[0], z[1] + p[1]]

    costs = {}
    for rev in (False, True):
        minus, plus, blank = weights[rev, -1], weights[rev, 1], weights[True, 0]
        np.testing.assert_allclose((minus + plus) / 2, blank, atol=1e-13, rtol=0)
        costs["reversed" if rev else "original"] = float(
            ((plus @ plus + minus @ minus) / 2 - blank @ blank) / 12
        )
    rates = []
    for q in runs.belt.POL:
        gates = {g: total(g, q) for g in (5, 9)}
        rates.append(
            dict(
                q=q,
                gate5=gates[5],
                gate9=gates[9],
                ninth_only=cover({9: gates[9]}, PAD),
                joint=cover(gates, PAD),
                relaxed=cover(gates, 0.001, bits=16),
            )
        )
    changes = {}
    for kind in ("joint", "relaxed"):
        spans = {row["q"]: row[kind] for row in rates}
        if all(len(z) == 1 for z in spans.values()):
            changes[kind] = even({q: z[0] for q, z in spans.items()})
    even_sign = even({q: brackets[9, q, True, 0] for q in runs.belt.POL})
    return dict(
        arms=len(meta),
        writes=sum(r["writes"] for r in meta.values()),
        seals=sum(len(r["seals"]) for r in meta.values()),
        electric_increment=costs,
        raw_even=even_sign,
        clock_even=changes,
        rates=rates,
        gate10=total(10, 0),
        thresholds=observations,
    )


def report():
    with ctx.workprec(128):
        data = analyse(runs.load(), json.loads(runs.BOOK.read_bytes())["cases"])
    return dict(receipt=packet.digest(runs.BOOK), **data)


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
