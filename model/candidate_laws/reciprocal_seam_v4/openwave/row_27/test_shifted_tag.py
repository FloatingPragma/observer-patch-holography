"""Replay both field shears including every charge outcome, then blind the gain."""

from cmath import exp
import json
from math import pi

import numpy as np
import pytest
import sympy as sp
from scipy.linalg import expm

from . import shifted_tag as t


def test_handoff_on_each_vacancy():
    d, lap, links, ports = t.ports.chart()
    trim, taps = t.pulse()
    assert trim == [12, 240]
    assert taps == sp.Matrix(
        [[0, 0, -41 / sp.S(6)], [0, 0, 14], [0, -4, -130 / sp.S(9)]]
    )
    assert sum(len(x) for x in t.exterior().values()) == 9
    read = sp.Matrix.hstack(-links[:, 0], links[:, 1], ports["R10"]).T
    first, second = 216 * ports["P8"], 12 * ports["P2"] + 240 * ports["J2"]
    # Omitting either correction changes the GH electric input.
    for kick in [12 * ports["P2"], 240 * ports["J2"]]:
        assert (links.T * d * kick)[0] != 0
    for launch in (0, 1):
        for sign in (-1, 0, 1):
            p = q = 0 * first
            for age in range(2):
                p = (
                    p
                    + sign * (first, second)[age - launch] * int(age >= launch)
                    - lap * q / 3
                )
                q = q + d * p
                assert links.T * q == sp.zeros(2, 1)
                assert all(x.is_integer for x in q)
                want = taps[:, age - launch] if age >= launch else 0 * taps[:, 0]
                assert read * q == sign * want
            for hole in range(4):
                e, g, h = [int(hole > i) - 1 for i in range(3)]
                current = (e + g) * links[:, 0] + h * links[:, 1]
                final = p + sign * launch * second - (lap * q + current) / 3
                measured = read * (q + d * final) + sp.Matrix([-g, h, 0])
                baseline = t.fs.traces([1, 2, 16])[1][:, hole].col_join(sp.Matrix([0]))
                assert measured == baseline + sign * taps[:, 2 - launch]


def test_direct_charge_and_controls():
    # Independent sweep on vacancy position times three ordered colour slots.
    unit = np.eye(27)
    x, y = [unit.reshape((3,) * 6).swapaxes(k, k + 1).reshape(27, 27) for k in (0, 1)]
    step = np.eye(108)
    for edge in range(3):
        swap = np.zeros((4, 27, 4, 27))
        for j in range(4):
            if j in (edge, edge + 1):
                swap[j, :, 2 * edge + 1 - j, :] = unit
            else:
                swap[j, :, j, :] = (x, y)[edge - int(j < edge)]
        price = np.diag(np.repeat([3, 2, 1, 0], 27)) / 108
        step = (
            expm(-1j * (price + pi * (np.eye(108) - swap.reshape(108, 108)) / 4)) @ step
        )
    output = (step @ step @ step)[:, -27:].reshape(4, 27, 27)
    # Direct parity projections followed by randomized assignment of all trials.
    chosen = sum(
        w * (unit + b * x) @ (unit + a * y) @ (unit + b * x) / (8 * 27)
        for (a, b), w in zip(
            ((1, 1), (1, -1), (-1, 1), (-1, -1)), (0.6, 1, 0.8, 0), strict=True
        )
    )
    receipt = json.loads(t.OUT.read_bytes())
    current = t.report()
    assert receipt["shifts"] == current["shifts"]
    assert receipt["stars"] == current["stars"]
    assert receipt["manifest_sha256"] == current["manifest_sha256"]
    assert receipt["P8_P2_J2"] == current["P8_P2_J2"]
    assert receipt["H8_off"] == current["H8_off"]
    for key, rho in (
        ("selected", 1.5 * chosen),
        ("remaining", 3 * (unit / 27 - chosen)),
        ("blank", unit / 27),
    ):
        vacancy = np.einsum("kij,jl,kil->k", output, rho, output.conj()).real
        for data in (receipt, current):
            row = data["sharp"][key]
            np.testing.assert_allclose(vacancy, row["vacancy_IGHV"], rtol=0, atol=1e-12)
            for mode, p, delayed in (
                ("prompt", 1, 0),
                ("delay", 0.75, 0.25),
                ("loss", 0.75, 0),
            ):
                assert abs(row[mode]["H8_above_13_5"] - p * vacancy[3]) < 1e-12
                assert row[mode]["H8_prompt"] == row[mode]["R10_prompt"] == p
                assert (
                    abs(
                        complex(*row[mode]["R10_third"])
                        - (p * exp(-7j * pi / 18) + 1 - p - 2 * delayed)
                    )
                    < 1e-12
                )


def test_unknown_gains_and_offsets():
    for p in (1, 0.75, 0.33):
        for g in (-0.27, 0.52, 1.32):
            c = t.moment(
                [-7, 0.1, 8], [0.7, 0.2, 0.1], [(14 * g, p), (0, 1 - p)], pi / 14
            )
            assert abs(t.prompt(c) - p) < 1e-13
    with pytest.raises(ValueError):
        t.prompt(1)
    # Absolute complex score error .004 per sign and off.
    eps = 0.008 / (0.99 - 0.004)
    assert (2 * 0.75 * eps + eps**2) / (4 * 0.75 - 2 * eps) < 0.0042
