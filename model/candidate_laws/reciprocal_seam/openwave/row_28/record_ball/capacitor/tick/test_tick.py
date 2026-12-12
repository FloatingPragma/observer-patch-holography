"""Check all three order bits together and test a moving oscillator independently."""

from cmath import phase
from fractions import Fraction as F
from itertools import product
import json
from math import acos, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from . import read


def test_replay():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert read.record() == saved
    assert [r["inside_charge"] for r in saved["cases"]] == [-17, 2]
    e = saved["forecast"]["rotation_margin"]
    for r in saved["cases"]:
        assert r["inferred"] == dict(isolated_product="1/36", step_squared="1/9")
        a, b = ([float(F(v)) for v in z["rotation"]] for z in r["readings"])
        assert abs(b[0] - a[0]) > 2 * e
        assert abs(b[1] - 2 * b[0]) > 3 * e
        assert abs(a[1] - 2 * a[0]) < 1e-12
        assert (
            abs(
                3
                * r["cut_sign"]
                * read.angle(*r["balanced_direct_positive_parities"])
                / 8
                - 1 / 36
            )
            < 1e-11
        )
    with pytest.raises(ValueError):
        read.angle([0.5, 0.5], [0.6, 0.5])


def test_parity_reader():
    # Arbitrary unread wave with three commuting translations. Include a reference.
    rng = np.random.default_rng(2026120202)

    def unitary(n):
        a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        return np.linalg.qr(a)[0]

    psi = unitary(14)[:, 0]
    free = np.kron(unitary(7), np.eye(2))
    # Work in each final order's unwritten frame so the terminal X,Y are plain Pauli.
    wave = []
    for word in product((0, 1), repeat=3):
        d = np.roll(
            np.eye(14),
            2 * sum(x * v for x, v in zip(word, [1, 2, -1], strict=True)),
            axis=0,
        )
        wave.append(d.T @ free @ d @ psi)
    xy = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]])]
    means = [[], []]
    for axes in product((0, 1), repeat=3):
        op = np.kron(np.kron(xy[axes[0]], xy[axes[1]]), xy[axes[2]])
        parity = np.vdot(wave, op @ wave).real / 8
        means[sum(axes) % 2].append((-1) ** (sum(axes) // 2) * parity)
    assert abs(4 * complex(*np.mean(means, axis=1)) - np.vdot(wave[0], wave[7])) < 1e-12


def test_both_waits_without_blank():
    # A genuine rotation on the oscillator, with a correlated number mixture.
    lam = 7
    theta = acos(1 - lam / 18)
    number = np.arange(54)
    a = np.diag(np.sqrt(number[1:]), 1)
    gen = (a.T - a) / sqrt(36 * 3 * np.sin(theta))
    psi = np.eye(54)[:, [1, 5]] * np.sqrt([0.6, 0.4])
    d, u = 2, -4
    booked = expm(d * gen)
    shifted = expm(u * gen) @ psi
    for n, price in [(1, 1), (2, 2 - lam / 9)]:
        free = np.exp(-1j * n * number * theta)[:, None]

        def overlap(initial):
            return np.vdot(booked @ (free * initial), free * (booked @ initial))

        before, after = overlap(psi), overlap(shifted)
        assert abs(after) > 0.3
        assert abs(phase(after * before.conjugate()) + price * d * u / 54) < 1e-12


def test_alias_and_common_phase():
    # Without a calibrated branch the same direct bias difference admits other costs.
    def ports(x):
        return [0.5 + x.real / 8, 0.5 + x.imag / 8]

    x = 0.76 * np.exp(0.33j)
    c = 1 / 108
    for v in [c, c + np.pi / 4]:
        y = x * np.exp(8j * v)
        assert abs(read.angle(ports(x), ports(y)) - 8 * c) < 1e-12
    # An extra interaction between the changed spectator and charged terminals biases it.
    wrong = x * np.exp(1j * (8 * c + 0.1))
    assert abs(read.angle(ports(x), ports(wrong)) - 8 * c) > 0.09
