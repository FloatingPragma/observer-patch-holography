"""Outward arithmetic on measured clock boxes and the exact regular comparison."""

import json
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import numpy as np
from .measure import read_clock

HERE = Path(__file__).resolve().parent
Q = iv.mpf


def sh(x):
    return (iv.exp(x) - iv.exp(-x)) / 2


def ch(x):
    return (iv.exp(x) + iv.exp(-x)) / 2


def enclose(x, a, b):
    assert Q(a).b < x.a and x.b < Q(b).a, (x, a, b)
    return [a, b]


def exact():
    phi = (1 + iv.sqrt(5)) / 2
    c = (phi + iv.sqrt(phi**2 + 4)) / 4
    k = 2 * iv.ln(c + iv.sqrt(c**2 - 1))
    B = 2 * sh(k) ** 2 / (1 - 1 / iv.sqrt(5))
    h = k / iv.sqrt(1 + B)
    pole = iv.sqrt(B)
    diameter = 2 * iv.ln(pole + iv.sqrt(1 + B)) / k
    w = 1 - 2 * sh(k / 2) ** 2 / B
    assert (1 + w * w).b < 2 and (Q(4) / 5 + 2 * w * w).a > 2
    return dict(
        optical=enclose(k, ".61496897", ".61496898"),
        lapse=enclose(1 / iv.sqrt(1 + B), ".62625871", ".62625872"),
        vacuum_per_hand=enclose(h, ".38512967", ".38512968"),
        max_same_lapse_time=enclose(diameter, "3.39655", "3.39656"),
        unit_inner=enclose(w, ".87408", ".87409"),
    )


def quartet(d, k, delta):
    # Use a numerical preconditioner only as an explicit trial matrix.
    # I - RG and the residual of the proposed solution are enclosed below.
    mid = float(k.mid)
    trial = np.linalg.inv(np.cosh(mid * d))
    y = [Q(str(float(z))) for z in trial.sum(axis=1)]
    R = [[Q(str(float(z))) for z in row] for row in trial]
    ix = range(4)
    G = [[ch(k * (int(d[i, j]) + delta)) if i != j else Q(1) for j in ix] for i in ix]
    f = [Q(1) if i == 0 else Q([".9996", "1.0004"]) for i in ix]

    def dot(a, b):
        return sum((a[j] * b[j] for j in ix), Q(0))

    cols = list(zip(*G))
    err = max(sum(abs(int(i == j) - dot(R[i], cols[j])) for j in ix).b for i in ix)
    assert err < Q(".2")
    norm = max(sum(abs(v) for v in row).b for row in R)
    resid = [f[i] - dot(G[i], y) for i in ix]
    correction = 4 * norm * max(abs(v).b for v in resid) ** 2 / (1 - err)
    # F'G^{-1}F = F'y + r'y + r'G^{-1}r.
    a = dot(f, y) + dot(resid, y) + Q([-correction.b, correction.b])
    assert a.a > 0 and a.b < 1
    return k * iv.sqrt(a)


def robust(times):
    # Actual common times come from dividing out clock gains, bounded
    # on every arm by the remote-wait intervention.
    assert F(4, 10000) * F(8001, 2000) + F(1, 2000) < F(25, 10000)
    e = Q(".0025")
    k0 = Q(".59")
    k1 = Q(".63")
    phi = (1 + iv.sqrt(5)) / 2

    def y(t):
        return (sh(k0 * t / 2) / sh(k0)) ** 2

    # Two short and two long incident edges, no timing fit.
    gap = phi - (phi - 1) * y(3)
    perturb = 2 * (y(2 + e) - 1 + y(3 + e) - y(3))
    assert gap.a > Q(".0187") and perturb.b < Q(".0164")
    assert (sh(k1 * (3 - e) / 2) / sh(k1 * (2 + e) / 2) - phi).a > Q(".0018")
    quartet_ids = [0, 2, 4, 5]
    sub = times[np.ix_(quartet_ids, quartet_ids)]
    boxes = [
        quartet(sub, Q([Q(i) / 1000, Q(i + 1) / 1000]), Q([-e, e]))
        for i in range(590, 630)
    ]
    root = Q([min(b.a for b in boxes), max(b.b for b in boxes)])
    # Tolerant angular contradiction on 6,0,3,4.
    maximum = 3 * e * (2 * k1 + 1 / (1 - e) + 1 / (2 - e))
    minimum = ((2 - e) ** 2 - (1 + 2 * e) ** 2) / (
        2 * sh(k1 * (3 + e)) * sh(k1 * (2 + e)) / k1**2
    )
    assert (4 * maximum).b < Q(".087") and minimum.a > Q(".11")
    return dict(
        optical=[".59", ".63"],
        vacuum_per_hand=enclose(root, ".37", ".40"),
        inverse_lapse_tolerance=".0004",
        time_tolerance=".0025",
        seventh_geometry_upper=".087",
        seventh_geometry_lower=".11",
    )


def run():
    prior = iv.dps
    try:
        iv.dps = 40
        record = json.loads((HERE / "readings.json").read_text())
        times = np.array(record["signal_times"])
        assert (
            read_clock(json.loads((HERE / "hands.json").read_text()), times.tolist())
            == record["exchange_hands"]
        )
        assert (times == times.T).all() and not np.diag(times).any()
        for i in range(5):
            assert times[i, (i + 1) % 5] == 2 and times[i, (i + 2) % 5] == 3
        assert list(times[5, :5]) == [2] * 5
        assert list(times[6, :]) == [1, 2, 3, 4, 3, 2, 0]
        return dict(ideal=exact(), count_allowance=robust(times))
    finally:
        iv.dps = prior


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    print(json.dumps(run(), indent=2))
