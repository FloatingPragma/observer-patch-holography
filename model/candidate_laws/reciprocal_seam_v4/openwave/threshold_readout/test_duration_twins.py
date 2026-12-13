"""Verify the symmetry, the individual time derivatives and both receiver choices."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm
import sympy as sp

from ...runner import check
from . import duration_twins as m

t = m.t
REC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), REC)
    for i, source in enumerate(REC["trials"]):
        arms = np.array(source["signed_arms"])
        delta = arms[0] - arms[1]
        assert max(abs(delta[:9])) < 1e-13
        np.testing.assert_allclose(delta[9:12], 0.003, rtol=0, atol=1e-13)
        np.testing.assert_allclose(delta[12:15], (-1) ** i * 0.003, rtol=0, atol=1e-13)
        assert min(source["weights"]) > 0.04
        assert (
            abs(source["held"][2] - source["forecast"][2] * REC["held_ratio"]) < 1e-13
        )
    assert abs(np.diff([x["signed_arms"][0][9] for x in REC["trials"]]).item()) > 0.002


def test_time_reversal_and_exact_rank():
    s, fields = t.d.sector(REC["chart"], t.ZERO)
    # A=central, B=inner, C=outer. Bare factors contain only active prices.
    diagonal = []
    gates = []
    for layer in s.layers:
        cuts = [t.d.BONDS.index(s.edges[j]) for j in layer]
        diagonal.append((fields[:, cuts] ** 2).sum(1) / 108)
        gates.append(expm(-1j * s._generator(layer)))
    a, b, c = gates
    q = np.diag(np.exp(-0.5j * (diagonal[0] - diagonal[2])))
    z = q @ a @ c @ q.conj().T
    np.testing.assert_allclose(q @ b, b @ q, atol=1e-14, rtol=0)
    np.testing.assert_allclose(z, z.T, atol=1e-14, rtol=0)
    assert np.linalg.norm(a @ c - (a @ c).T) > 0.01
    half = expm(-0.5j * s._generator(s.layers[1]))
    middle = half @ z @ half
    np.testing.assert_allclose(middle, middle.T, atol=1e-14, rtol=0)
    np.testing.assert_allclose(
        middle.real @ middle.imag, middle.imag @ middle.real, atol=1e-14, rtol=0
    )
    # An independent real basis at the half visit gives unchanged probabilities.
    _, modes = np.linalg.eigh(middle.real + 0.43 * middle.imag)
    assert (
        np.linalg.norm(
            modes.T @ middle @ modes - np.diag(np.diag(modes.T @ middle @ modes))
        )
        < 1e-11
    )
    np.testing.assert_allclose(
        abs(b @ half.conj().T @ modes), abs(half.conj().T @ modes), rtol=0, atol=1e-14
    )

    pairs = t.d.PAIRS
    eye = sp.eye(15)
    mirrored = sp.Matrix.vstack(
        *[
            eye[i, :] + eye[pairs.index((5 - y, 5 - x)), :]
            for i, (x, y) in enumerate(pairs)
        ]
    )

    def space(edges):
        return sp.Matrix.vstack(
            *[
                mirrored[i, :]
                - mirrored[pairs.index(tuple(j + (j == k) for j in pair)), :]
                for k in edges
                for i, pair in enumerate(pairs)
                if k in pair and k + 1 not in pair
            ]
        )

    x, y = space([2]), space([0, 4])
    assert (mirrored.rank(), x.rank(), y.rank(), sp.Matrix.vstack(x, y).rank()) == (
        9,
        2,
        4,
        5,
    )


def test_fifteen_independent_derivatives():
    s, fields = t.d.sector(REC["chart"], t.ZERO)
    steps, v, *_ = t.spectrum(REC["chart"])
    rho = [(v * np.array(x["weights"])) @ v.conj().T for x in REC["trials"]]
    dt = 1e-5
    for i, layer in enumerate(s.layers):
        terms = []
        for k, edge in enumerate(t.d.BONDS):
            j = s.edges.index(edge)
            h = np.diag(fields[:, k] ** 2 / 108)
            if j in layer:
                h += np.pi / 4 * (np.eye(15) - np.eye(15)[s.swaps[j]])
            terms.append(h)
        for k, h in enumerate(terms):

            def trial(tau):
                gen = sum(terms) + tau * h
                return steps[-1] @ steps[i + 1].conj().T @ expm(-1j * gen) @ steps[i]

            price = 1j * steps[-1].conj().T @ (trial(dt) - trial(-dt)) / (2 * dt)
            for mixture in rho:
                assert (
                    abs(np.trace(mixture @ price) - REC["by_layer_and_cut"][i][k])
                    < 1e-9
                )


def test_certified_resolution():
    bank = np.array(REC["calibration"]["frequencies"])
    meter = np.vstack([bank[:50], bank[50] - bank[51], bank[52] - bank[53]])
    assert np.sqrt(15 * (50 + 8)) * 1e-6 < 0.00003
    assert np.sqrt(15 * 52) * 1e-6 < 0.00003
    assert 0.01405 - 0.00003 > 0.014
    assert 0.0137 - 0.00003 > 0.0136
    assert 0.06 + (1e-6 + 0.00003 * 0.06) / 0.014 < 1 / 15
    # One signed reading and the static record still leave a direction unresolved.
    with pytest.raises(ValueError, match="Unresolved"):
        m.floor(meter[:-1], 10000)
    for i, trial in enumerate(REC["trials"]):
        p = np.array(trial["centered_1e8"]) / m.GRID
        assert np.linalg.norm(p) < 0.06
        target = np.r_[np.zeros(50), 0.003, 0.003 * (-1) ** i]
        assert np.linalg.norm(meter @ (p / m.GRID) - target) < 1e-6


def test_held_reverse_and_linear_response():
    c = REC["chart"]
    steps, v, left, right, _ = t.spectrum(c)
    reverse = m.pulses(c, v, left, 7, True)
    for trial in REC["trials"]:
        weights = trial["weights"]
        p = reverse @ weights
        np.testing.assert_allclose(
            (p[0] - p[1])[[9, 12, 15]], trial["held"], rtol=0, atol=1e-13
        )
        rho = (v * np.array(weights)) @ v.conj().T
        for n, y in zip([3, 4, 5], trial["held"], strict=True):
            f = np.linalg.matrix_power(steps[-1], n)
            read = f.conj().T @ np.diag(right) @ f
            derivative = 1j * np.trace(
                rho @ (read @ np.diag(left) - np.diag(left) @ read)
            )
            assert abs(y + 2 * np.sin(56 / 108) * derivative) < 1e-13


def test_minimal_static_and_two_port_reader():
    # Only deposited calibrations enter the decoder, no new propagation.
    old = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
    assert old["chart"] == REC["chart"] and old["training_pulse"] == REC["held_pulse"]
    bank = np.array(REC["calibration"]["frequencies"])
    chosen = [3, 6, 10, 11, 15, 16, 19, 22, 27, 45, 46, 47, 50, 51]
    anchor = np.full(15, m.GRID, dtype=np.int64)
    raw = np.vstack([anchor, bank[chosen]])
    assert m.floor(raw, 820000) == 0.0082
    a = raw / m.GRID
    # The earlier 14 delayed contrasts separate all stationary populations.
    ports = np.array(old["training_ports"])
    delta = ports[0] - ports[1]
    rounded = np.rint(ports * m.GRID).astype(np.int64)
    assert m.floor(np.vstack([anchor, rounded[0] - rounded[1]]), 450000) == 0.0045
    assert np.sqrt(15 * 14 * 4) * 1e-6 < 0.00003
    # Test the map on every prepared mode, so it applies to all mixtures.
    targets = np.vstack([(bank[52] - bank[53]) / m.GRID, delta])
    linear = np.linalg.solve(a.T, targets.T).T
    np.testing.assert_allclose(linear @ a, targets, atol=1e-13, rtol=0)
    amplifications = abs(linear[:, 1:]).sum(axis=1)
    assert max(amplifications) < 111
    assert amplifications[0] < 32 and amplifications[3] < 55
    for source in REC["trials"]:
        # Unpulsed rates from the common reference and both raw count-9 arms.
        y = np.r_[
            1,
            np.full(9, 1 / 15),
            np.full(3, 4 / 15),
            np.array(source["signed_arms"])[:, 9],
        ]
        p = np.linalg.solve(a, y)
        assert min(p) > 0.04
        assert np.linalg.norm(p - source["weights"]) < 1.2e-7
        predicted = linear @ y
        assert abs(predicted[0] - source["forecast"][1]) < 3e-9
        np.testing.assert_allclose(predicted[1:4], source["held"], atol=2e-8, rtol=0)
