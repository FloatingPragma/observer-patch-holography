"""Finite response identities and independent controls for the five-holder guide."""

import json
import numpy as np
from sympy import Matrix

from . import first_replies as m


def test_receipts():
    data = json.loads(m.OUT.read_text())
    assert data == m.read()
    assert data["proper_area"] is data["proper_time"] is None
    for row in data["cases"].values():
        table = np.array(row["blank_tag"]) / m.UNIT
        q, w = m.decode(table[:3])
        assert abs(q - np.array(row["local"]) / m.UNIT).max() < 1e-8
        assert abs(w - row["total"] / m.UNIT) < 1e-8
        assert row["balance"] <= 1
        assert abs(sum(row["local"]) - row["total"]) <= 3


def test_tag_identity():
    # Check the complete effect on the unmeasured pair opposite the sender.
    g = np.eye(9) - (1 + 1j) * m.st.src.o.patch.a.ODD
    u = np.kron(np.eye(3), g) @ np.kron(g, np.eye(3))
    for layer in (np.eye(27), np.kron(g, np.eye(3)), u):
        terms = []
        for probe in (False, True):
            e = np.zeros((9, 9), complex)
            for x in m.v.settings():
                read = layer.conj().T @ np.kron(np.eye(9), x) @ layer
                e += (
                    np.einsum(
                        "ij,jkil->kl",
                        x if probe else m.v.MIXED,
                        read.reshape(3, 9, 3, 9),
                    )
                    / 12
                )
            terms.append(e)
        assert np.max(abs(terms[0] - np.eye(9) / 3)) < 1e-13
        expected = (np.eye(9) + 3 * m.st.src.o.patch.a.ODD) / 8 if layer is u else 0
        assert np.max(abs(1.5 * (terms[1] - terms[0]) - expected)) < 1e-13


def test_inversion_and_last_start():
    ident = np.eye(243)
    p = [(ident - m.st.src.o.swaps(3)(j, j + 1)) / 2 for j in range(4)]
    g = [ident - (1 + 1j) * op for op in p]

    def pull(w, op):
        return w.conj().T @ op @ w

    local = [
        2 * p[0],
        p[0] + 2 * pull(g[0], p[1]),
        p[2] + 2 * pull(g[2], p[1]),
        p[2] + 2 * pull(g[2], p[3]),
        2 * p[3],
    ]
    layers = g[0] @ g[2], g[1] @ g[3]
    bank = []
    w = ident
    for n in range(5):
        row = []
        for j in range(3):
            a = j + (j + n) % 2
            b = 2 * j + 1 - a
            c = 2 * b - a
            receiving = w if c < 0 or c > 3 else g[c] @ w
            row.append(pull(receiving, p[b]))
        bank.append(row)
        w = layers[n % 2] @ w
    bank = np.array(bank)
    selected = bank[:, ::2].reshape(10, 243, 243)
    inferred = np.einsum("ab,aij->bij", m.COEFF, selected)
    assert np.array_equal(inferred, np.stack(local))
    early = np.einsum("ab,aij->bij", m.EARLY, bank[:3].reshape(9, 243, 243))
    assert np.array_equal(early, inferred)
    assert np.array_equal(np.einsum("ab,abij->ij", m.WEIGHTS, bank[:3]), 3 * sum(local))
    # Dyadic matrices on a one-marker code. Even here the final exposure is required.
    idx = 3 ** np.arange(4, -1, -1)
    small = selected[:, idx][:, :, idx].reshape(10, 25)
    small = np.c_[small.real, small.imag] * 2**21
    assert np.array_equal(small, np.rint(small))
    assert Matrix(small.astype(int).tolist()).rank() == 10
    assert m.COEFF.sum(axis=1).tolist() == [2, 0, 3, 4, 2, 4, 0, 0, 0, -2]


def test_travel_and_forecast():
    data = json.loads(m.OUT.read_text())
    v = data["travel"]
    for name, row in v.items():
        assert row["predicted_repeat"] == row["repeat"][4][0]
        trials = (
            np.array(data["cases"][name]["blank_tag"] + row["later_probes"]) / m.UNIT
        )
        for t in range(5):
            direction = (-1) ** t
            q, total = m.decode(trials[t : t + 5, ::direction])
            assert abs(q[::direction] - np.array(row["local"][t]) / m.UNIT).max() < 1e-8
            assert abs(total - data["cases"][name]["total"] / m.UNIT) < 1e-8
    for key in ("local", "flux", "repeat"):
        a, b, c = (np.array(v[name][key]) for name in ("minus", "plus", "marked"))
        assert np.array_equal(2 * c, a + b)
        if key == "repeat":
            assert np.array_equal(a[:4], b[:4])
            assert a[4, 0] - b[4, 0] == -m.UNIT // 10
        else:
            assert np.array_equal(
                a - b,
                (1 if key == "local" else -1)
                * np.eye(len(a))[:, ::-1]
                * (8 * m.UNIT // 10),
            )
    # Error in two predicted rates with independently perturbed inputs.
    cost = (2 * 8 * m.WEIGHTS.sum() / 3 + 2 * 4 * m.st.WINDOW[:4].sum()) / 8
    assert cost == 37


def test_reciprocity_with_fixed_directional_errors():
    data = json.loads(m.OUT.read_text())["cases"]

    def sides(name, right):
        def contrast(k):
            return 1.5 * np.diff(np.array(data[name][k]) / m.UNIT, axis=-1)[..., 0]

        a, b = contrast("blank_tag"), contrast("direct")
        if right:
            return np.array([[a[1, 2], b[2, 0], b[3, 0]], [a[0, 2], b[2, 1], b[3, 1]]])
        return np.array([[a[0, 0], b[1, 1], b[0, 1]], [a[1, 0], b[1, 0], b[0, 0]]])

    for right in (False, True):
        arms = np.hstack(
            [sides("second_harmonic", right), sides("reference", right)[::-1]]
        )
        delta = 3 * (1e-5 + 0.5 / m.UNIT)
        assert arms.min() > delta
        assert np.prod(arms[0] - delta) > 1.0555 * np.prod(arms[1] + delta)
