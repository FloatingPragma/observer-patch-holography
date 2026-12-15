"""Integer propagation at two common stops and checks of endpoint-factor cancellation."""

from fractions import Fraction as F
from itertools import permutations

import numpy as np

HOMES = "DGHI"
ID = np.eye(3, dtype=np.int64)
S = np.eye(9, dtype=np.int64).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)


def step(r, i, j):
    # Retain both integer numerators, (I+iS) rho (I-iS). Divide by trace at readout.
    if j == "fresh":

        def d_mix(x):
            marginal = x.reshape(3, 27, 3, 27).trace(axis1=0, axis2=2)
            return 3 * x + np.kron(ID, marginal)

        return d_mix(r), d_mix(i)
    a = HOMES.index(j)
    r, i = r.reshape((3,) * 8), i.reshape((3,) * 8)
    u, v = r - i.swapaxes(1, a), i + r.swapaxes(1, a)
    return (u + v.swapaxes(5, a + 4)).reshape(81, 81), (
        v - u.swapaxes(5, a + 4)
    ).reshape(81, 81)


def readings(p, hold=False):
    records = {7: {}, 8: {}}
    sector = np.eye(9, dtype=np.int64) + (1 - 2 * p) * S
    for k, sender in enumerate(HOMES):
        local = [ID] * 4
        local[k] = np.diag([1, 0, 0])
        middle = sector if sender in "DI" else np.kron(*local[1:3])
        r = np.kron(np.kron(local[0], middle), local[3])
        i = np.zeros_like(r)
        for t, a in enumerate(("D", "H", "I", "fresh", "fresh", "D", "H", "I"), 1):
            if t != 8 or not hold:
                r, i = step(r, i, a)
            if t < 7:
                continue
            for j, receiver in enumerate(HOMES):
                if sender == receiver:
                    continue
                diag = (
                    r.diagonal().reshape((3,) * 4).swapaxes(0, j).reshape(3, 27).sum(1)
                )
                assert diag[1] == diag[2]
                records[t][sender + receiver] = F(
                    int(diag[0] - diag[1]), int(diag.sum())
                )
    return records


def triangle(x):
    return x["DH"] * x["HG"] * x["GD"] / (x["DG"] * x["GH"] * x["HD"])


def shapes(x):
    return x["GD"] * x["HI"] / (x["GI"] * x["HD"]), x["GH"] * x["ID"] / (
        x["GD"] * x["IH"]
    )


def test_real_relay_and_holding_control():
    for p in (0, 1):
        bank = readings(p)
        for t in (7, 8):
            vals = bank[t]
            assert vals["DG"] == (F(5 + 21 * p, 128) if t == 7 else F(19, 128))
            assert vals["HG"] == (F(7, 16) if t == 7 else F(3, 32))
            assert vals["HI"] == (F(1, 4) if t == 7 else F(19, 32))
            assert vals["GI"] == (F(1, 8) if t == 7 else F(7, 128))
            assert vals["GD"] == F(5, 32) and vals["HD"] == F(1, 8)
            assert vals["DH"] == F(35 + 15 * p, 128) and vals["GH"] == F(3, 16)
            assert vals["ID"] == F(29 + 9 * p, 128) and vals["IH"] == F(
                27 + 15 * p, 256
            )
        a, b = bank[7], bank[8]
        assert triangle(a) / triangle(b) == F(266, 3 * (5 + 21 * p))
        assert tuple(x / y for x, y in zip(shapes(a), shapes(b), strict=True)) == (
            F(7, 38),
            1,
        )
        # Leaving GI idle for just the eighth slot gives no change.
        assert readings(p, hold=True)[8] == a
    assert F(266, 78) > F(11, 9) ** 6


def test_independent_losses_and_reciprocal_control():
    a, b = readings(0), readings(1)
    p = F(2, 5)
    measured = {}
    for t in (7, 8):
        x = {}
        for j, (s, r) in enumerate(permutations(HOMES, 2)):
            sender = F(1, 2 + t * HOMES.index(s))
            receiver = F(t, 11 + HOMES.index(r))
            fixed = F(j + 1, 13)
            reciprocal = F(2, t + HOMES.index(s) + HOMES.index(r))
            x[s + r] = (
                (a[t][s + r] * (1 - p) + b[t][s + r] * p)
                * sender
                * receiver
                * fixed
                * reciprocal
            )
        measured[t] = x
    loop = triangle(measured[7]) / triangle(measured[8])
    assert (F(266, 3) / loop - 5) / 21 == p
    # Changing just one symmetric pair leaves the loop fixed and alters one shape.
    base = measured[8]
    changed = {k: v / (2 if k in ("GI", "IG") else 1) for k, v in base.items()}
    assert triangle(changed) == triangle(base)
    u, v = shapes(base)
    assert shapes(changed) == (2 * u, v)
    # Equal factors on all spokes, and a different one on all tip pairs.
    scaled = {k: w * (F(1, 3) if "G" in k else F(1, 4)) for k, w in base.items()}
    assert shapes(scaled) == (u, v)
    for key, value in base.items():
        assert scaled[key] == value * (F(2, 3) if "G" in key[0] else F(1, 2)) * (
            F(2, 3) if "G" in key[1] else F(1, 2)
        )


def test_one_or_two_independently_calibrated_home_controls():
    sender = {h: F(j + 1, 7) for j, h in enumerate(HOMES)}
    receiver = {h: F(5 - j, 6) for j, h in enumerate(HOMES)}
    a, b = readings(0), readings(1)
    p = F(1, 3)
    gains = {t: {xy: (1 - p) * a[t][xy] + p * b[t][xy] for xy in a[t]} for t in (7, 8)}
    for u, v in ((F(2, 5), F(2, 5)), (F(1, 3), F(1, 4))):
        y = {}
        for pair, ref in gains[7].items():
            i, j = pair
            record8 = (
                gains[8][pair] * sender[i] * receiver[j] * (u if "G" in pair else v)
            )
            y[pair] = (record8 / ref) * (ref / gains[8][pair])
        centre = sender["G"] * receiver["G"]
        tip = sender["D"] * receiver["D"]
        c = y["GH"] * y["DG"] / (y["DH"] * centre)
        d = y["GD"] * y["DH"] / (y["GH"] * tip)
        if u == v:
            assert c == u
        assert d == v and c * d == u * u
