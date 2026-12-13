"""Calibrated delayed ports on the four separated inputs of each outer test."""

import json
from pathlib import Path
from fractions import Fraction as Q

import numpy as np

from . import outer_pair as o
from ..row_15 import second_mean


def test_delayed_price():
    f = o.f
    rows = json.loads(Path(o.__file__).with_suffix(".json").read_bytes())
    prior = json.loads(Path(second_mean.__file__).with_suffix(".json").read_bytes())
    assert rows["manifest"] == prior["manifest_sha256"]
    c = complex(*prior["centered"])
    assert abs(c) < 0.00116
    data, _, _ = f.e.m.sector(12)
    words, stride, codes, cuts = data
    swaps, colour = f.e.projection()
    turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in swaps]
    gates = [f.e.m.gate(j, data, turns) for j in range(11)]
    phase = np.exp(-1j * (cuts.astype(float) ** 2).sum(1) / 108)
    left, g, i, _ = f.half(True)
    right, h, j, _ = f.half(False)
    starts = list(zip(np.repeat(i, 4), np.tile(j, 4), strict=True))
    s = (f.WORDS[:, 5, None] == 0) | (f.WORDS[None, :, 0] == 0)
    bank, factors = [], []
    for name, (iy, iz) in o.PAIRS.items():
        row = rows["comparisons"][name]
        y, z = np.zeros((2, 120, 120))
        y[starts[iy]] = z[starts[iz]] = 1
        u = s * f.bridge().reshape(s.shape) * (left @ z @ right.T)
        v = s * (left.conj().T @ y @ right.conj())
        for a, b, key, sign in ((y, u, "after", 1), (v, z, "before", -1)):
            p, q = np.linalg.norm(a), np.linalg.norm(b)
            assert abs(p * q - row[key]["weight"]) < 1e-12
            assert abs(np.vdot(a, b)) < 1e-12
            for arm, expected in zip((1j, -1j), row[key]["means"], strict=True):
                x = (a / p + arm * b / q) / np.sqrt(2)
                assert not np.any(x[~s])
                assert abs(np.vdot(x, g @ x + x @ h.T) - expected) < 1e-11
                bank.append(x)
                factors.append(-arm.imag * sign * p * q / 2)

    # Use the complete joined sector twice. Only the final overlap can be
    # restricted to the original sparse launch support.
    values = np.stack(bank, axis=2)
    a, b = np.nonzero(np.any(values != 0, axis=2))
    full = np.column_stack([f.WORDS[a], f.WORDS[b]])
    where = np.searchsorted(codes, full @ stride)
    np.testing.assert_array_equal(words[where], full)
    source = values[a, b, None, :] * colour[None, :, None]
    flight = np.zeros((len(words), 5, len(bank)), complex)
    flight[where] = source
    for delay in (1, 2):
        for layer in rows["layers"]:
            flight *= phase[:, None, None]
            for k in layer:
                gates[k](flight)
        np.testing.assert_allclose(
            (abs(flight) ** 2).sum((0, 1)), 1, rtol=0, atol=1e-12
        )
        r = (source.conj() * flight[where]).sum((0, 1))
        ports = np.array([(1 + r.real) / 2, (1 + r.imag) / 2])
        assert np.all((ports >= 0) & (ports <= 1))
        re, im = ((2 * ports - 1) * factors).reshape(2, 3, 4).sum(2)
        if delay == 1:
            assert np.max(abs(np.r_[re, im])) < 1e-12
            continue
        np.testing.assert_allclose(
            re, [0.00054467717, -0.00013046390, -0.00016675053], atol=1e-11, rtol=0
        )
        np.testing.assert_allclose(
            im, [0.00104581305, -0.00051686852, 0.00125477213], atol=1e-11, rtol=0
        )
        signed = ((1j * r * c.conjugate()).real * factors).reshape(3, 4).sum(1)
        np.testing.assert_allclose(
            signed, c.imag * re - c.real * im, atol=1e-15, rtol=0
        )
        np.testing.assert_allclose(
            signed * 1e6, [-0.329936, 0.282789, -1.103753], atol=1e-6, rtol=0
        )
        # For a single pre-rotated port with calibrated phase and gain.
        z = 1j * c.conjugate() / abs(c)
        measured = ((1 + (z * r).real) / 2 * factors).reshape(3, 4).sum(1)
        np.testing.assert_allclose(2 * abs(c) * measured, signed, atol=1e-15, rtol=0)
        assert max(np.abs(factors).reshape(3, 4).sum(1)) < 1.576
        price_error = np.sqrt(2) * 1e-8 + 2 * np.sqrt(2) * 1e-7 * 0.00116
        assert price_error < 1.6e-8
        assert min(abs(signed)) > 1.576 * 1.6e-8 + 2e-6 * 0.00116
    gaps = [rows["comparisons"][k]["difference"] for k in o.PAIRS]
    np.testing.assert_allclose(
        gaps, [0.00276827, 0.00236102, 0.00075939], atol=5e-9, rtol=0
    )


def test_all_degree_two_coefficients():
    # Exact perturbation margins around the printed quadrature contrasts.
    a = np.array([54467717, -13046390, -16675053], dtype=object)
    b = np.array([104581305, -51686852, 125477213], dtype=object)
    delta = Q("2.4e-6")
    assert Q("2e-6") + Q("1.576") * Q("2e-7") + Q("1e-11") < delta
    assert max(abs(np.r_[a, b])) < 126000000
    err = Q("1.25e-8")
    assert 4 * Q(".00126") * delta + 2 * delta**2 < err
    normal = [Q(b[i] * a[j] - b[j] * a[i], 10**22) for i, j in [(1, 2), (2, 0), (0, 1)]]
    lower = [Q(".18"), Q(".65"), Q(".10")]
    assert all(
        (x - err) / (sum(normal) + 3 * err) > y
        for x, y in zip(normal, lower, strict=True)
    )
    gaps = [Q(".00276827"), Q(".00236102"), Q(".00075939")]
    bound = sum(u * (v - Q("22.1e-6")) for u, v in zip(lower, gaps, strict=True))
    assert bound > Q(".00132") * Q("1.576")
