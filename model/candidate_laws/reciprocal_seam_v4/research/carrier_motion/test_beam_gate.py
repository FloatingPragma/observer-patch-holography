"""Independent pulse polynomials and Gaussian gate bounds."""

import json
from fractions import Fraction as F
from itertools import pairwise, product

import numpy as np
import pytest
from flint import arb, ctx

from ....reciprocal_seam.electric import swap_term
from . import beam_gate as gate
from . import wave_source
from .test_beam_tides import chart


def test_clock_delivery():
    # After freezing, transport either occupancy to the receiver
    # and invert the booking through every GHI colour history.
    doc = json.loads(gate.RAW.read_bytes())
    names = doc["holders"]
    ports = json.loads((gate.HERE / "phase_chart.json").read_bytes())["ports"]
    lookup = wave_source.fork.cached(ports)
    guards = {}
    for sink in [*doc["guards"], 1549365873]:
        guards[sink] = 5
        guards.update({i: 1 for i in ports[str(sink)][1:]})
    for h, route in {
        "P": [
            1549354425,
            1549354378,
            1549354381,
            1549354373,
            1549354375,
            1549354372,
            1549354416,
        ],
        "T": [
            1549365874,
            1549365875,
            1549365873,
            1549365884,
            1549365887,
            1549365886,
            1549365881,
            1549365883,
            1549365880,
        ],
    }.items():
        assert route[-1] == names[h]
        assert route[1::-1] == doc["standards"][h]["pair"]
        for a, b in pairwise(route):
            assert (b, True) in lookup(a).values()
        for vacancy in "VHGI":
            for word in product([1, 2, 3], repeat=3):
                labels = guards.copy()
                labels[names[vacancy]] = 0
                labels.update(
                    zip((names[t] for t in "VHGI" if t != vacancy), word, strict=True)
                )
                for near in (0, 1):
                    labels[route[1]], labels[route[0]] = near, 1 - near
                    for path in (route[1:], route):
                        q = {i: labels.get(i, 0) for i in path}
                        original = q.copy()
                        links = list(pairwise(path))
                        flux = dict.fromkeys(links, 7)
                        for i, j in links:
                            z = swap_term(q[i], q[j], flux[i, j])
                            assert z.amplitude == 1
                            q[i], q[j], flux[i, j] = z.left, z.right, z.flux
                        assert q[path[-1]] == original[path[0]]
                        for i, j in reversed(links):
                            z = swap_term(q[i], q[j], flux[i, j])
                            q[i], q[j], flux[i, j] = z.left, z.right, z.flux
                        assert q == original and set(flux.values()) == {7}


def test_polynomials():
    C, A, row, base, _ = chart()
    doc = json.loads(gate.RAW.read_bytes())
    w, j, i, t = (row(k) for k in ("PW", "JK", "IK", "TX"))
    k = i + j

    def M(x):
        return C @ ((x @ C) / (9 * A))

    def G(x, n):
        if n == 0:
            return x * 0
        z = M(x)
        if n == 1:
            return z
        if n == 2:
            return 2 * z - M(z)
        assert n == 3
        return 3 * z - 4 * M(z) + M(M(z))

    def covariance_and_launch(key):
        direct = key == "tags"
        relay = j if key == "J" else k
        a = t if direct else w
        b = t if direct else i if key == "IK" else relay
        pts = [(0, w), (1, w)]
        if not direct:
            pts.append((1, relay))
        pts.append((2, w))
        if key == "IK":
            pts.append((3, w))
        columns = []
        rows = []
        for n, x in pts:
            e = x - sum(G(x, l) for l in range(1, n + 1))
            if n == 0:
                phi = 0 * x
            elif n == 1:
                phi = x
            elif n == 2:
                phi = 2 * x - M(x)
            else:
                phi = 3 * x - 4 * M(x) + M(M(x))
            p = np.array([13.5 * G(x, n - r) @ v if r < n else 0 for r, v in pts])
            columns.append(np.r_[3 * (e @ C), (phi @ C) / A, p])
            offset = 2 if x is k else 1 if x is j else 0
            rows.append(
                np.r_[base @ e - offset, 9 * G(x, n) @ a, 9 * G(x, max(n - 1, 0)) @ b]
            )
        return np.array(rows), np.array(columns) @ np.array(columns).T + 4 * np.eye(
            len(rows)
        )

    for key, ref in doc["channels"].items():
        mean, cov = covariance_and_launch(key)
        assert np.max(abs(mean - ref["means"])) < 1e-12
        assert np.max(abs(cov - ref["covariance"])) < 1e-12
    for m, g in [(row("HG"), -1 / 648), (row("VH"), 1 / 162)]:
        assert m @ w == 0 and M(w) @ m == 0
        assert abs(M(M(w)) @ m - g) < 1e-14
    assert M(w) @ i == 0 and abs(9 * G(w, 2) @ i - 1 / 72) < 1e-14


def test_tail_certificates():
    with ctx.workprec(144):

        def q(m, v):
            return (m / (2 * arb(v)).sqrt()).erfc() / 2

        def mixed(m, v, u):
            return (q(m - u, v) + q(m + u, v)) / 2

        tag = (
            2 * q(24, 22)
            + 2 * q(24, "16.778")
            + mixed(72 - arb(1) / 162, "41.585", arb(480) / 9)
        )
        early = 2 * q(144, 22) + 2 * q(48, "16.778")
        receive = q(24 - arb(1) / 3, "10.853")
        direct = mixed(144 - arb(1) / 162, "43.835", arb(1056) / 9)
        gap = 144 - arb(48) * 37 / 36 - arb(".024") - 32
        late = (1 / (arb(162) * 32) + q(gap, "54.897").sqrt()) ** 2
        assert tag < arb(".000953") and early < arb("2e-31") and receive < arb("4e-13")
        assert direct < arb(".0000142") and late < arb("4e-8")
        assert 1 - (tag + early + receive + direct + late) > arb(".99903")
        assert 2 * 336 * (-2 * 32768 * arb(".018") ** 2).exp() < arb("1e-6")


def test_receipts_and_controls():
    data = gate.make()
    assert data == json.loads((gate.HERE / "beam_gate.json").read_bytes())
    for stage in data["stages"].values():
        for name, trial in stage.items():
            ratio = trial["half_echo_over_received"]
            lo, hi = trial["P_first_over_second_gap"]
            assert lo < (2 if name == "drift" else 1) < hi and hi - lo < 0.001
            for key, (lo, hi) in ratio.items():
                val = 1 + 0.5 * (key == "IK_late") + 0.5 * (name == "drift")
                assert val - 0.0004 < lo < val < hi < val + 0.0004
            lo, hi = trial["received_over_sent_modular"]
            assert lo < (2 if name == "uniform" else 1) < hi
            for key, (a, b, c, d) in trial["gate_counts"].items():
                assert a == 0 and a <= b <= c <= d
                if name == "one":
                    assert d < 32
                elif name == "mute":
                    assert d <= 1
                elif name == "random":
                    assert abs(d / 32768 - 0.5) < 0.006
                elif name == "drift":
                    assert b == 0 and d >= 32724 and (c <= 1 if key == "IK" else c == d)
                else:
                    assert 32724 <= c == d <= 32748
                    assert b <= 2 if key == "IK" else b == c


def test_loss_and_calibration():
    t = {k: gate.fixed(1) for k in ("K", "J", "IK", "IK_late")}
    with pytest.raises(ValueError):
        gate.gate({"4095": 1}, 2, t)
    with pytest.raises(ValueError):
        gate.gate({"0": 1}, 1, t)
    t["K"] = gate.fixed(F(5, 4))
    assert gate.gate({"4095": 1}, 1, t)["gate_counts"]["K"] == [0, 1, 1, 1]
