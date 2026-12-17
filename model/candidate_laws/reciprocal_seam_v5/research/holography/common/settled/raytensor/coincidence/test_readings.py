"""Checks independent of the stored rounded reports."""

from math import asin, pi, sqrt

import numpy as np
from scipy.integrate import quad

from . import forecast as f
from . import frames
from . import reader as m
from . import reference as r
from . import volume as v

B = 4 / (3 * pi * sqrt(2))


def fits(pair, target):
    return abs(pair[0] - target) <= pair[1]


def test_tape():
    data = f.load("reference.json")
    r.experiment.replay(r.run(), data)
    lo, rate, hi = data["rate"]
    assert lo < B < rate < hi
    l, h = f.dwell_moment(data)
    assert 0.749997 < l < 0.75 < h < 0.750003
    assert max(abs(lo / B - 1), abs(hi / B - 1)) < 7e-6
    live, hit, tie = r.durations(r.M)
    assert np.all(np.diff(live) < 0)
    last = r.coefficients(r.M)[-1]
    tail = 1 / B - sum(live[:-1])
    assert 6 * last * (r.M + 1) / (r.M + 1.5) * (1 - 1 / r.M) < tail < 6 * last
    assert sum((2 * np.arange(r.M) + 1) * live[:-1]) < 12 * sqrt(r.M)
    assert abs(sum(hit) + sum(tie) + live[-1] - 1) < 1e-14
    for n in (0, 1, 2, 7, 15, 63):
        p = quad(lambda x, n=n: 3 * x * x * ((1 + x * x) / 2) ** n, 0, 1, epsabs=1e-15)[
            0
        ]
        assert abs(p * r.coefficients(n)[-1] - live[n]) < 1e-14
    assert abs(3 * pi / (16 * sqrt(2)) - sum(hit)) <= live[-1]
    rows = data["word_check"]["rows"]
    assert rows[-1][1] > rows[-1][2] + 0.0009
    assert rows[-1][2] > B


def test_held_normal_and_clocks():
    assert m.run() == f.load("marks.json")
    table = f.read()
    for case, report in table["centre"].items():
        for i, word in enumerate(m.panel.settings()):
            t, x, y, z = map(float, word.normal)
            target = {
                "sharp": (t + 0.6 * x + 0.8 * y) ** 2,
                "independent": x * x + y * y + z * z,
                "shuffle": 0,
            }[case]
            for k in ("angle", "clock"):
                assert fits(report[k]["all"][i], target)
            assert (
                abs(
                    m.source(word, case, np.zeros(3), float(m.equal.D))
                    - 0.5
                    - float(m.equal.D) ** 2 * target / (36 * 168)
                )
                < 1e-14
            )
        for k in ("angle", "clock"):
            assert fits(report[k]["ten"], target)
        for k in ("ticket", "source", "direct_eleventh"):
            if k in report:
                assert fits(report[k], target)
    for row in table["rest"]:
        h = row["prediction"]
        for key in ("angle", "clock", "direct"):
            assert fits(row[key], h)
        for key, mult in (("single", 0.5), ("two_gates", 2)):
            assert fits(row[key], mult * h)
            assert not fits(row[key], h)


def test_cost_and_admitted_counts():
    data = f.load("marks.json")
    rate = f.read()["rate"][1]
    for records in [*data["centre"].values(), data["rest"]]:
        rest = records is data["rest"]
        for i, banks in enumerate(records):
            y = m.APERTURES[i if rest else 0]
            s = sqrt(1 - y @ y)
            for row in banks:
                a = row["angle"]
                assert sum(a["signs"]) == a["confirmed_active"] + a["fair_active"]
                assert abs(a["reference_marks"] / m.N - rate) < f.ERR
                assert abs(a["both"] / m.N - rate * s / sqrt(2)) < f.ERR
                assert abs(a["offers"] / m.N - 4) < 2e-6
                assert abs((a["offers"] + a["gate_losses"]) / m.N - 128 / 7) < 1e-5
                completed = row["clock"]
                assert (
                    abs(completed["hit"] / m.N - m.N / completed["pairs"]) < 2 * f.ERR
                )
                assert completed["checkpoints"][-1][1] == 0
                assert completed["checkpoints"][-1][2] == m.N - completed["hit"]
                q = sum(a["signs"]) / m.N
                assert abs(sqrt(q / 2) * s - m.N / completed["pairs"]) < 2 * f.ERR


def test_fixed_and_moving_cuts():
    data = f.load("volume.json")
    r.experiment.replay(v.run(), data)
    dwell = data["dwell"]
    assert abs(dwell["launch_r2"] - 0.6) < 0.002
    assert abs(dwell["hit_r2"] - 0.5) < 0.002
    assert 0.73 < dwell["dwell_r2"] < 0.77
    for ball in data["balls"]:
        R = ball["R"]
        s = sqrt(1 - R * R)
        h = 1 / (126 * pi)
        ticket = 0.8 * R**4 * s * h
        row = v.result(ball)
        for k in ("fixed", "ticket"):
            assert fits(row[k], ticket)
        for k in ("single", "unadjusted"):
            assert not fits(row[k], ticket)
        assert fits(row["area"], 2 * s * (1 - 2 * R**2) * h)
        assert fits(row["volume"], (R**3 - 1.2 * R**5) * h / ((asin(R) - s * R) / 2))
        a, b = v.probabilities(R, B)
        assert abs(18 * (a["ticket"] - b["ticket"]) - ticket) < 2e-15
        for arm, high in zip((a, b), v.probabilities(R, B, 40), strict=True):
            assert max(abs(arm[k] - high[k]) for k in arm) < 1e-14
        roots, moved = v.moved(R, B)
        assert roots[0] < R < roots[1]
        assert 2e-7 < (ticket - moved) / ticket < 5e-7
        assert abs(moved - v.moved(R, B, 36)[1]) < 1e-14


def test_signed_frame_failure():
    for mode in True, False:
        rows, e = frames.defects(mode)
        assert e < 10**-55
        assert abs(rows["odd"][1]) > 10**-16
        assert abs(rows[1][0]) > 1.0e-12
        assert 0.9999995 < frames.small(mode) < 0.9999998
    for word in m.panel.settings():
        t, *w = map(float, word.normal)
        w = np.array(w)
        b = f.U + w * (1 + f.U @ w / (1 + t))
        lam = float(frames.scale(word))
        assert abs(b @ b - lam) < 2e-15
        E = float(m.equal.D) ** 2 / 36
        z = 4 / (3 * pi)
        p = E * lam / 168
        Q = 0.5 + z * p / (1 + 4 * p * p)
        H = -(Q - 0.5) * np.eye(3) - z * E / 14 * (1 - 4 * p * p) / (
            1 + 4 * p * p
        ) ** 2 * np.outer(b, b)
        P = 2 * Q
        simple = 3 / P - 3 - 2 * np.trace(H) / P**2
        correction = (np.trace(H) ** 2 - np.trace(H @ H)) / (Q * (1 - Q) * P**2)
        assert abs(frames.curvature(z, lam, E) - simple - correction) < 2e-15
