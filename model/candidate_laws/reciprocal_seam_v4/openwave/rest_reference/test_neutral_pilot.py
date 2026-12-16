"""Native gate, signed pilot, infinite-line residual and clock controls."""

from itertools import product
import json
from math import exp, pi, sqrt

import numpy as np
from flint import acb, acb_mat, arb, ctx
from scipy.linalg import expm

from . import neutral_pilot as p
from .test_branch_ratio import apply


def test_exact_eight_seat_basis():
    b = p.m.b
    for f in (-1, 0):
        sites, guide, start = b.source(f)
        assert sites[4:] == [1370899719, 1370899718, 1370899724, 1370899727]
        s = b.sg.dynamics.Sector(
            guide.edges,
            dict.fromkeys(sites, 0) | {sites[0]: 5, sites[1]: 4},
            guide.fluxes[start],
        )
        assert len(s.words) == 56 and s.exterior == guide.exterior
        pairs = [
            (sites.index(s.owners[w.index(5)]), sites.index(s.owners[w.index(4)]))
            for w in s.words
        ]
        gates = [expm(-1j * s._generator(active)) for active in s.layers]
        assert len(gates) == 2
        for reverse in (False, True):
            trial = p.pilot(f, reverse)
            x, y = trial["send"]
            basis = np.eye(len(pairs))[[pairs.index((0, i)) for i in (x, y)]]
            cols = basis.T @ np.array(
                [[1, 0, 1 / sqrt(2), 1 / sqrt(2)], [0, 1, 1j / sqrt(2), -1j / sqrt(2)]]
            )
            for gate, ref in zip(gates, trial["rates"], strict=True):
                cols = gate @ cols
                actual = np.sum(
                    abs(cols[[j == trial["receive"] for i, j in pairs]]) ** 2, axis=0
                )
                np.testing.assert_allclose(actual, ref, rtol=0, atol=2e-13)
            np.testing.assert_allclose(
                trial["rates"], [[0] * 4, [0.25, 0.25, 0.5, 0]], atol=2e-13
            )
            assert abs(trial["mixed"] - 0.25) < 1e-13


def test_blank_dispersion():
    # A local transfer gain fixes the speed only within the uniform coherent repeat.
    turn = p.m.b.gates(0)[1]
    for q in (0.001, 0.012, 0.07):
        z = np.diag([np.exp(-1j * (pi + q)), 1])
        sweep = z @ turn @ z.conj().T @ turn
        phase = abs(np.angle(np.linalg.eigvals(1j * sweep)))
        np.testing.assert_allclose(
            np.cos(phase), 0.5 + 0.5 * np.cos(q), atol=1e-13, rtol=0
        )
        assert max(phase) / q < 1 / sqrt(2)
        if q == 0.001:
            assert min(phase) / q > 0.7071067


def check_ray(f, q, j):
    b = p.m.b
    ang, vec = b.lines(f, q)
    d = arb(2 * f + 3) / 36
    g = arb.pi() / 4

    def gate(x):
        return (acb_mat([[g, -g], [-g, g + x]]) * acb(0, -1)).exp()

    wave = dict(
        zip(
            product((0, 1), map(int, b.OFFSETS)),
            map(lambda x: acb(complex(x)), vec[:, j]),
            strict=True,
        )
    )
    evolved = apply(wave, gate(d), gate(0), arb.pi() + arb(float(q)))
    z = acb(0, -arb(float(ang[j])) - d).exp()
    assert off_in_arc(ang)
    assert abs(p.m.pa.norm(wave) - 1) < arb("1e-12")
    assert sum(
        abs(evolved.get(k, 0) - z * wave.get(k, 0)) ** 2
        for k in evolved.keys() | wave.keys()
    ) < arb("1e-24")
    return ang[j]


def off_in_arc(ang):
    return 0 < ang[0] < ang[1] < 0.97 and ang[1] - ang[0] > 0.01


def test_moving_waves():
    saved = json.loads(p.OUT.read_bytes())
    fresh = json.loads(json.dumps(p.report()))

    def match(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                match(a[k], b[k])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                match(x, y)
        elif isinstance(a, float):
            assert abs(a - b) < 1e-10
        else:
            assert a == b

    match(fresh, saved)
    assert (
        2 * fresh["questions"] * exp(-2 * fresh["copies_per_question"] * p.ERR**2)
        < 0.01
    )
    for panel in fresh["panels"]:
        rest = panel["rest"]
        assert abs(rest["two_sweeps"] - rest["half_angle"]) < 1e-11
        for t in panel["trials"]:
            x, y = t["pitches"]
            assert -0.023 < x < 0 < y < 0.023
            with ctx.workprec(128):
                a, b = (check_ray(panel["field"], q, j) for j, q in enumerate((x, y)))
            port = t["fringe"]
            assert abs(port["half_angle"] - (b - a) / 2) < 1e-11
            assert abs(port["half_pitch"] - (y - x) / 2) < 1e-11
            for r in (port, rest):
                np.testing.assert_allclose(
                    np.array(r["norms"][:2]) + r["norms"][2:], 4, rtol=0, atol=1e-11
                )
            np.testing.assert_allclose(
                t["velocities"], t["lab"]["beta"] / sqrt(2), rtol=0, atol=1e-10
            )
            assert t["tolerance"]["epsilon"][1] < -0.052
            assert t["tolerance"]["clock"][1] < 0.892 < 0.94 < t["lab"]["clock_box"][0]
            assert abs(p.m.control(t["beta"])) < 1e-13
