"""Raw clock, controlled arrival and tagged-delay tests in the v5 World."""

import json
from math import pi

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from ..row_04.coherent_exit import exit_rate
from . import arrival as a

DATA = json.loads(a.OUT.read_bytes())


def test_receipt_and_source():
    assert a.run() == DATA
    assert DATA["attempts"] == 524288
    assert abs(DATA["calibration"] / a.TRIALS - 0.5) < 0.004
    arms = DATA["launches"]
    assert (
        arms["sharp"]["leaves"]
        == arms["even"]["leaves"]
        == arms["odd"]["leaves"]
        == 0.5
    )
    assert arms["plus"]["leaves"] == 1 and arms["minus"]["leaves"] == 0
    assert arms["plus"]["exchange"] == arms["minus"]["exchange"] == pi / 4
    assert arms["odd"]["exchange"] - arms["even"]["exchange"] == pi / 2


def independent(row):
    """Two identical neutral stocks in the full native ordered sector.
    Keep one parked beyond the absorbing contact. Monitor all interior moves."""
    names = row["homes"]
    ranks = row["priority"]
    order = sorted(range(len(ranks)), key=ranks.__getitem__)
    indices = [sorted(names).index(h) for h in names]
    links = [(indices[j], indices[j + 1]) for j in order]
    sector = a.v5.Sector(
        links,
        {i: 4 * int(i in (indices[0], indices[-1])) for i in indices},
        [0] * len(links),
    )
    assert not np.any(sector.fluxes)
    pulses = {}
    for j, edge in enumerate(order):
        pulses[edge] = expm(-1j * sector._generator([j]))

    def state(x, y):
        return next(
            k
            for k, word in enumerate(sector.words)
            if word[indices[x]] and word[indices[y]]
        )

    for data in row["stations"]:
        r = data["range"]
        ref = r + 1
        start = state(0, ref)
        entry = state(1, ref)
        assert abs(abs(pulses[0][entry, start]) ** 2 - 0.5) < 1e-13
        for k in range(1, r):
            x, y = state(k, ref), state(k + 1, ref)
            assert abs(abs(pulses[k][y, x]) ** 2 - 0.5) < 1e-13
            assert abs(abs(pulses[k][x, y]) ** 2 - 0.5) < 1e-13
        # At failure the marker is behind the detector, on arrival it is at r.
        i, j, k = state(0, ref), state(0, r), state(r, ref)
        u = pulses[r]
        assert abs(abs(u[j, i]) ** 2 - 0.5) < 1e-13
        assert abs(abs(u[k, k]) ** 2 - 1) < 1e-13
        assert abs(abs((u @ u)[j, i]) ** 2 - 1) < 1e-13


def test_actual_occupied_instrument():
    for key in ("guide", "fork"):
        independent(DATA[key])
        counts = DATA[key]["survey"]["furthest"]
        assert sum(counts) == a.TRIALS
        d = len(counts) - 1
        for i, x in enumerate(counts):
            p = 1 / (2 * d) if i == d else 1 / (2 * i * (i + 1)) if i else 0.5
            assert abs(x / a.TRIALS - p) < 0.004
        assert (
            abs(
                DATA[key]["survey"]["steps_given_far_sum"] / counts[-1]
                - (d * d + 2) / 3
            )
            < 0.12
        )


def check_rate(n, d, observed):
    """Use the first-tick generating function on each side of the clock band."""
    delta = arb(1) / 200
    rate = d.sqrt()
    assert abs(arb(observed) / n - rate) < delta
    for sign in (-1, 1):
        # The tilt is a free Chernoff parameter. Slow clocks need a smaller
        # value to keep the waiting-time transform close to one.
        tilt = arb(7) / 5000 if d < arb(1) / 10 else delta
        z = arb(1) - sign * tilt
        k = ((rate + sign * delta) * n).floor() + 1
        log_bound = k * (1 - (1 - z) / (1 - (1 - d) * z).sqrt()).log() - n * z.log()
        assert log_bound < -12


def test_both_clocks_and_passage():
    n = a.TRIALS
    with ctx.workprec(192):
        check_rate(n, arb(1) / 2, DATA["blank"]["ticks"])
        check_rate(n, arb(1) / 2, DATA["blank"]["separate_ticks"])
        for label in ("guide", "fork"):
            for rec in DATA[label]["stations"]:
                r = rec["range"]
                for mark, pred in (("marked", 1 / r), ("free", float(exit_rate(r)))):
                    used = rec[mark + "_hit_given_departure"]
                    assert abs(used - pred) < 1.1e-12
                    assert rec[mark + "_writes"] <= a.LIMIT
                    h = rec[mark]
                    p = arb(used) / 2
                    check_rate(n, (1 - p) / 2, h["ticks"])
                    check_rate(n, (1 - p * p) / 2, h["separate_ticks"])
                    assert abs(h["two_visit_empty"] / n - (1 - used / 2)) < 0.004
                    assert abs(h["arrivals"] / n - used / 2) < 0.004
                    assert abs(h["changes"] / n - (1 - used / 2) / 2) < 0.004
        # 58 renewal clocks, 3*28 binary fractions, 16 bins and one launch.
        # Apply the clock band before squaring. It does not bound F by .005.
        assert 2 * 58 * arb(-12).exp() + 2 * 101 * (
            -2 * n * arb(".004") ** 2
        ).exp() < arb(".001")
