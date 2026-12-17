"""Independent fourth-moment, geometry, filter and count checks."""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import asin, cos, pi, sin

import numpy as np
from scipy.integrate import quad

from ..scatter import shells
from ..skyboost.interval import MONOMIALS
from ..skywalk.kernel import close
from . import experiment as e
from . import panel as p


def test_design_and_gates():
    v, w, _ = p.design()
    assert len(v) == 57 and min(w) > 0
    close(w.sum(), 1)
    for k in range(1, 5):
        for indices in combinations_with_replacement(range(3), k):
            val = w @ v[:, indices].prod(axis=1)
            counts = np.bincount(indices)
            target = (
                0
                if (counts % 2).any()
                else 1 / 6
                if k == 2
                else 1 / 16
                if max(counts) == 4
                else 1 / 48
            )
            close(val, target)
    r2 = (v * v).sum(axis=1)
    q = 2 / 7 * (3 * (1 + v @ v.T) ** 2 + np.outer(1 - r2, 1 - r2)) * w
    close(p.transition(v, v, w), q)
    close(p.radius_filter(v, w), 48 * w * (0.5 - r2))
    # Explicit integer arithmetic for all four pilot launches.
    for codes, rep in zip(p.CODES, p.REPS, strict=True):
        a, b = np.array([1, 0, 0, 0]), np.zeros(4, dtype=int)
        for c in codes:
            z = (a + 1j * b) * 2
            if c % 8 < 6:
                i, j = shells.PAIRS[c % 8]
                x, y = z[i], z[j]
                z[i], z[j] = (x + y - 1j * (x - y)) / 2, (x + y + 1j * (x - y)) / 2
            z *= (-1j) ** np.array([(c >> (3 + 2 * i)) & 3 for i in range(4)])
            a, b = z.real.astype(int), z.imag.astype(int)
            assert np.array_equal(z, a + 1j * b)
        assert a @ a + b @ b == 4**5
        xyz = (
            2 * (a[:2] @ a[2:] + b[:2] @ b[2:]),
            2 * (a[:2] @ b[2:] - b[:2] @ a[2:]),
            2 * (a[:2] @ a[:2] + b[:2] @ b[:2]) - 4**5,
        )
        assert sorted(map(abs, xyz)) == [64 * n for n in rep]


def test_post_launch_integral():
    v, w, _ = p.design()
    rng = np.random.default_rng(142)
    # No prescribed ray or parity. A signed observed input is allowed.
    a = rng.normal(size=len(v))

    def value(s):
        points = np.vstack([np.eye(3), -np.eye(3)]) * sin(s)
        q = p.transition(points, v, w)
        ampl = a - w @ a
        total = 0
        for _ in range(34):
            total += q.mean(axis=0) @ ampl
            ampl = p.transition(v, v, w) @ ampl
        return 16 * cos(s) * total / (3 * pi)

    x = asin(p.R)
    integral = quad(lambda z: sin(z) ** 2 * value(z), 0, x)[0]
    area = 3 * cos(x) * integral / sin(x) - sin(x) ** 2 * value(x)
    close(area, float(p.ATTENUATION) * p.AREA * (p.radius_filter(v, w) @ a))


def test_native_selection_and_tensor():
    v, w, _ = p.design()
    for mixed in (False, True):
        u = np.zeros(3) if mixed else np.array([0.6, 0.8, 0])
        data = []
        for f in p.settings():
            n = np.array(f.normal, float)
            gamma, k = n[0], n[1:]
            sign = u + k * (1 + k @ u / (gamma + 1))
            accept, b = p.observe(f, mixed)
            close(b / float(f.gain), sign)
            close(accept / float(f.gain), gamma + k @ u)
            close(sign @ sign, (gamma + k @ u) ** 2 + u @ u - 1)
            # First two angular modes are predicted directly at new probes.
            prod = (v @ sign) ** 2
            signed = w @ prod - prod
            data.append(p.radius_filter(v, w) @ signed)
            close(data[-1], sign @ sign)
            probes = np.array([[0.125, 0.25, 0.625], [-0.5, 0.25, -0.25]])
            response = p.probe(probes, v, w, p.visit(v, w)) @ signed
            close(
                response,
                4
                / (3 * pi)
                * float(p.ATTENUATION)
                * (sign @ sign / 6 - (probes @ sign) ** 2),
            )
        tab, h = p.decoder()
        r = np.r_[1, u]
        tensor = np.outer(r, r) - (u @ u - 1) * np.diag([-1, 1, 1, 1])
        close(tab @ data[:10], [tensor[i, j] for i, j in MONOMIALS])
        close(h @ tab @ data[:10], data[-1])


def test_banks():
    reg = json.loads((e.HERE / "receipt.json").read_text())
    e.replay(e.rounded(e.run()), reg)
    for name in ("ray", "mixture"):
        for row in reg[name]["frames"]:
            n = row["trials_per_cell"]
            for k in ("spatial", "second_bank"):
                bank = np.array(row[k])
                assert bank.shape == (57, 7)
                assert (bank >= 0).all() and (bank.sum(axis=1) == n).all()
            d = float(F(row["gain"]))
            obs = row["readings"]
            close(obs["unsigned"][0], row["unsigned_pairs"] / (d * d * n), 1e-9)
            for key in ("unsigned", "area", "two_clocks", "raw_aperture"):
                estimate, width, target = obs[key]
                assert abs(estimate - target) < width
        held = reg[name]["frames"][-1]["readings"]
        unsigned = reg[name]["decoded"]["unsigned"]
        err = abs(held["area"][0] - unsigned["held_estimate"])
        assert (err < held["area"][1] + unsigned["held_width"]) == (name == "ray")
    direct = reg["ray"]["frames"][-1]["readings"]
    assert (
        direct["raw_aperture"][0] - direct["raw_aperture"][1]
        > direct["area"][0] + direct["area"][1]
    )
    assert abs(direct["successful_only"] - 1) < 1e-10
