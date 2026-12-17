"""Independent checks on the local charge clock and its two source ambiguities."""

import json
from math import atan, cos, pi, sin, sqrt, tan

import numpy as np

from . import probe as p

REC = json.loads((p.HERE / "receipt.json").read_text())


def test_law_and_interval():
    # Closed two-level solution, independent of the ten-home evolution.
    k, d = pi / 4, 1 / 216
    a = sqrt(k**2 + d**2)
    split = (k * sin(a) / a) ** 2
    offset = 2 * atan(d / a * tan(a))
    v = 4 * split * (1 - split)
    data = p.run_clock()
    eps = sqrt(25 / (2 * p.N))
    assert abs(split - REC["first_Y"] / p.N) <= eps
    for name, n in zip(p.STOPS, [54, 55, 56, 56, 60], strict=True):
        angle = n / 108 + offset
        p.close(data[name], v * cos(angle / 2) ** 2)
        row = REC["records"][name]
        assert abs(row["Y"] / p.N - data[name]) < eps
        assert abs(row["dephased_Y"] / p.N - v / 2) < eps
        lo, hi = row["advance"]
        assert lo < (n - 54) / 108 < hi
    bank = REC["records"]
    assert bank["open"]["advance"][1] < bank["parallel"]["advance"][0]
    assert bank["parallel"]["advance"][1] < bank["both"]["advance"][0]
    assert bank["both"]["advance"][1] < bank["padded"]["advance"][0]


def test_gauge_and_bridge():
    # Diagonal rephasing leaves terminal probabilities alone, whereas a
    # real TH exchange opens the block and defeats the spectator proof.
    sector, keep = p.apparatus()
    g = sector._generator((7,))
    free = np.setdiff1d(np.arange(len(g)), keep)
    assert np.max(abs(g[np.ix_(keep, free)])) > 0.78
    c = p.pulse_pair()
    turn = np.diag(np.exp(1j * np.array([-1.1, 0.7])))
    split = turn @ c @ turn.conj().T
    move = np.diag(np.exp(-1j * np.array([0, 56 / 108])))
    p.close(abs(split @ move @ split) ** 2, abs(c @ move @ c) ** 2)


def test_opposed_node():
    m, d = p.admission(p.SITES["node"])
    # Stationary moments <v_i v_j> and <v_i v_j v_k v_l>.
    k = 122 / 125
    p.close(d.sum(), 0)
    p.close(d[0] / m[0], k**2 / (144 * (1 - k**2 / 6)))
    p.close(p.admission(p.SITES["crossing"])[1].sum(), 1 / 4200)
    assert 142 < 0.1354458 * 4200 / 4 < 143


def test_signed_comparisons():
    predicted = p.run_clock()["both"]
    for name, site in REC["sites"].items():
        slopes = []
        for cond in (False, True):
            active = []
            radius = 0
            for z in (-1, 1):
                row = site["questions"][str(z)]
                table = np.array(row["menu_by_label_by_HY"])
                assert table.sum() == p.N
                assert abs(table[:, :, 1].sum() / p.N - predicted) < 2.7e-5
                public = table[0] if cond else table.sum(axis=0)
                active.append(public[:2].sum() / public.sum())
                radius += 18 * sqrt(25 / (2 * public.sum()))
            reading = 18 * (active[1] - active[0])
            key = "opposed_conditional_slope" if cond else "admitted_slope"
            assert abs(reading - site[key]) < radius
            slopes.append((reading - radius, reading + radius))
        if name == "node":
            assert slopes[0][0] < 0 < slopes[0][1] < slopes[1][0]
        if name == "control":
            assert slopes[0][1] < 0


def test_ray_reversal_and_rate():
    # The raw direction changes sign. The two independent ray signs in a
    # paired question can be reversed together for every choice of axes.
    raw = np.array(REC["reversal"]["plus_XYZ_from_AC"]) / p.N
    assert np.max(abs(2 * raw - 1 - np.stack([p.RAY, -p.RAY], axis=1))) < 5.4e-5
    signs = np.stack([p.RAY, -p.RAY])
    p.close(np.outer(signs[0], signs[0]), np.outer(signs[1], signs[1]))
    for name, y in p.SITES.items():
        r = np.linalg.norm(y)
        s = sqrt(1 - r**2)
        e = np.r_[0, y * s / r, -r]
        n = np.array([1, 0, 0, 0, 0])
        for u in signs:
            ray = np.r_[1, u, 0]
            b = u @ y
            # Evaluate the mixed strain on both fixed unit tangents.
            rates = []
            for tangent in (1.25 * n + 0.75 * e, 1.25 * n - 0.75 * e):
                rates.append(-2 * b * (ray @ tangent) * tangent[-1] / 7)
            expected = REC["sites"][name]["crossing_per_unit_one_minus_alpha"]
            assert abs(rates[0] - rates[1] - np.sign(b) * expected) < 1e-9
