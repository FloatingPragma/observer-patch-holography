"""Direct duration variation, terminal words and two independent blind controls."""

import json
from itertools import combinations, product
from math import log

import numpy as np
from flint import nmod_mat

from . import free_switch as f
from . import source_variation as s

n = f.n


def test_no_logarithm_for_any_combination_of_switches():
    # The trace pairing locates the conserved extension over Q(i).
    # Compute the exact reduction at i -> 33, p=109. The nonsingular
    # trace Gram makes this a good reduction with distinct eigenvalues.
    p, imag = 109, 33
    assert (imag**2 + 1) % p == 0

    def mod(data):
        return nmod_mat((data % p).tolist(), p)

    x, y = n.sweep()
    sweep = (x + imag * y) % p
    powers = [n.EYE]
    for _ in range(41):
        powers.append(powers[-1] @ sweep % p)
    powers = np.array(powers)
    traces = mod(powers.reshape(42, -1) @ powers.transpose(0, 2, 1).reshape(42, -1).T)
    assert traces.rank() == 42
    inverse = traces.inv()
    rows = []
    for i, j, k in n.REGIONS:
        a, b = n.swap(i + j), n.swap(i + k)
        w4 = 2 * n.EYE - a @ b - b @ a
        rhs = mod(np.einsum("ijk,kj->i", powers, w4)[:, None])
        coefficients = np.array((inverse * rhs).tolist(), int).ravel()
        pinched = np.einsum("ijk,i->jk", powers, coefficients) % p
        centred = mod(pinched - n.EYE * (int(pinched.trace()) * pow(42, -1, p) % p))
        for item in (centred, centred**p):
            rows.append(np.array(item.tolist(), int).ravel())
    assert mod(np.array(rows)).rank() == 4


def test_local_unprobed_action():
    eye, x, y, z, xy, yx = s.BASIS
    p, q = (eye - x) / 2, (eye - y) / 2

    def turns(t, relative=1):
        return (eye + (-1j * np.exp(-1j * relative * t) - 1) * q) @ (
            eye + (-1j * np.exp(-1j * t) - 1) * p
        )

    tx = (eye + 1j * x) / (1 + 1j)
    other = tx.conj().T @ q @ tx
    a = p + other
    w = (2 * eye - xy - yx) / 4
    c = (3 * eye - x - y - z) / 2
    # All matrix entries in these checks are dyadic and small.
    np.testing.assert_array_equal(2 * a - a @ a, w)
    np.testing.assert_array_equal(2 * a @ a @ a - 6 * a @ a + 5.5 * a, c)
    np.testing.assert_array_equal((p - other) @ (p - other), w)
    np.testing.assert_allclose(
        np.linalg.eigvalsh(a),
        np.repeat([0, 0.5, 1.5, 2], [10, 8, 8, 1]),
        atol=1e-13,
        rtol=0,
    )
    step = 1e-5
    for direction in (1, -1):
        slope = (turns(step, direction) - turns(-step, direction)) / (2 * step)
        np.testing.assert_allclose(
            1j * turns(0).conj().T @ slope, p + direction * other, atol=4e-10, rtol=0
        )
    for t in (-0.76, 0.5, 1.8):
        delta = turns(t, -1) - turns(0)
        np.testing.assert_allclose(
            delta.conj().T @ delta, 2 * (1 - np.cos(t)) * w, atol=2e-14, rtol=0
        )

    # The same terminal word determines both means on all invariant inputs.
    words = np.array(list(product(range(3), repeat=3)))
    e = sum(
        (words[:, i] == words[:, j]).astype(int) for i, j in combinations(range(3), 2)
    )
    np.testing.assert_array_equal(s.six_traces(np.diag(3 - 2 * e) - c), [0] * 6)
    np.testing.assert_array_equal(s.six_traces(np.diag(e - 5 * (e == 3)) - w), [0] * 6)
    level = (log(2) / 3 + log(3) / 10) * 1.5 - 0.75 * (3 * log(3) / 10)
    assert 0 < level < log(2) + 0.3 * log(3)


def test_held_changes_against_native_sweep():
    receipt = f.report()
    assert json.loads(f.OUT.read_text()) == json.loads(json.dumps(receipt, default=str))
    # Compute the complete ordered matrix of first and second moments
    # independently in orthonormal coordinates, including the two omitted prices.
    columns, words, *_ = n.basis()
    basis, change = np.linalg.qr(columns)
    back = np.linalg.inv(change)
    sweep = np.eye(42, dtype=complex)
    active = []
    for edge in n.VISITS:
        swap = change @ n.swap(edge) @ back
        active.append(sweep.conj().T @ swap @ sweep)
        sweep = ((np.eye(42) + 1j * swap) / (1 + 1j)) @ sweep
    products = np.array([a @ b for a, b in product(active, repeat=2)])
    active = np.array(active)
    for name, row in receipt["trials"].items():
        delta = np.zeros_like(sweep)
        power = np.eye(42, dtype=complex)
        for value in row["sine_coefficients"]:
            power = power @ sweep
            delta += float(value) * (power - power.conj().T) / (84j)
        np.testing.assert_allclose(
            sweep @ delta @ sweep.conj().T, delta, atol=2e-14, rtol=0
        )
        np.testing.assert_allclose(
            np.trace(active @ delta, axis1=1, axis2=2), 0, atol=2e-14, rtol=0
        )
        np.testing.assert_allclose(
            np.trace(products @ delta, axis1=1, axis2=2), 0, atol=2e-14, rtol=0
        )
        for idx in range(4):
            delayed = sweep.conj().T @ active[idx] @ sweep
            predicted = row["nonzero_traces"]["DG,next_" + n.VISITS[idx]]
            measured = np.trace(
                delta @ (1j * (active[0] @ delayed - delayed @ active[0]))
            )
            np.testing.assert_allclose(measured, float(predicted), atol=2e-14, rtol=0)
        # Unprobed terminal full-word frequencies, after one whole sweep.
        distribution = np.sum((basis @ delta) * basis, axis=1)
        for group in n.REGIONS:
            sites = [n.LABELS.index(i) for i in group]
            equal = sum(
                (words[:, i] == words[:, j]).astype(int)
                for i, j in combinations(sites, 2)
            )
            observed = distribution @ equal / 8
            expected = (
                float(row["terminal_equal_sum_high_minus_low"]) if name == group else 0
            )
            np.testing.assert_allclose(observed, expected, atol=1e-14, rtol=0)
            np.testing.assert_allclose(
                distribution @ (equal - 5 * (equal == 3)), 0, atol=1e-14, rtol=0
            )
