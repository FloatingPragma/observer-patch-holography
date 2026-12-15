"""Independent full-effect, exact exposure order and adverse phase tests."""

import json
from itertools import product
import numpy as np
import sympy as sp
from . import seven_flow as s, seven_sweep as q


def test_all_phases_and_transfer():
    _, layers, _ = s.registration()
    # Global phase is immaterial. Enumerate every assignment modulo pi.
    # Angles on a connected sweep are forced to these multiples by the
    # quarter-turn condition, beginning with zero at A.
    phases = np.array([(0, *p) for p in product(range(4), repeat=6)])
    for k in range(6, 11):
        for pair in layers[(k - 1) % 4]:
            i, j = map(s.NAMES.index, pair)
            phases = phases[(phases[:, i] - phases[:, j]) % 4 == 2]
            phases[:, [i, j]] -= 1
        if k == 9:
            assert len(phases) == 1
            np.testing.assert_array_equal(
                phases[0] % 4, (s.UNITS - [1, 3, 2, 3, 1, 1, 1]) % 4
            )
    assert len(phases) == 0
    D = np.diag(np.exp(1j * s.UNITS * np.pi / 4))
    for n, (R, angles) in enumerate(q.rotations(layers, s.UNITS), 6):
        U = s.propagator(layers, 5, n)
        np.testing.assert_allclose(
            U @ D, np.diag(np.exp(1j * angles * np.pi / 4)) @ R, atol=1e-14, rtol=0
        )


def test_two_settings_on_the_whole_response():
    # All 49 Hermitian directions, including coherences with the seventh
    # holder, and raw measurements on all 128 trial outcomes per setting.
    D, E = s.detector(), s.detector(angles=q.SECOND)
    for i in range(7):
        for j in range(i + 1):
            for c in [1, 1j] if i != j else [1]:
                x = np.zeros((7, 7), complex)
                x[i, j] = c
                x[j, i] = complex(c).conjugate()
                a, b = [q.sign_probabilities(x, M) for M in (D, E)]
                np.testing.assert_allclose(q.all_pairs(a, b), x, atol=1e-13, rtol=0)
    assert 1 + 8 / 3 * sum(1 / np.sin(k * np.pi / 14) for k in (1, 2, 3)) < 23.407


def test_exact_control():
    def swap(a, b):
        x = sp.eye(7)
        x.row_swap(a, b)
        return x

    eye = sp.eye(7)
    contacts = [
        [(2, 3), (1, 5)],
        [(3, 4), (0, 1)],
        [(3, 6)],
        [(1, 2)],
        [(2, 3), (1, 5)],
    ]
    rho = (eye - eye[:, 1] * eye[5, :] - eye[:, 5] * eye[1, :]) / 7
    assert rho.eigenvals() == {sp.Rational(1, 7): 5, 0: 1, sp.Rational(2, 7): 1}
    # The entire measurement, as opposed to just the pair correlations.
    D = s.detector()
    np.testing.assert_allclose((D[:, 1] * D[:, 5].conj()).real, 0, rtol=0, atol=1e-16)
    for k, visit in enumerate(contacts, 6):
        for pair in visit:
            S = swap(*pair)
            rho = ((eye + sp.I * S) * rho * (eye - sp.I * S) / 2).expand()
        expected = [sp.Rational(1, 7)] * 7
        if k == 10:
            expected[1] += sp.Rational(1, 14)
            expected[5] -= sp.Rational(1, 14)
        assert list(rho.diagonal()) == expected


def test_held_receipt():
    saved = json.loads(q.OUT.read_bytes())
    check = json.loads(json.dumps(q.report()))
    for name, row in saved["cases"].items():
        for field, v in row.items():
            np.testing.assert_allclose(v, check["cases"][name][field], rtol=0, atol=1)
        if name.startswith("tenth"):
            assert row["first"] == saved["cases"]["uniform"]["first"]
        a, b = [np.array(row[f]) / s.SCALE for f in ["first", "second"]]
        x = q.all_pairs(a, b)
        _, layers, _ = s.registration()
        for k, reference in zip(saved["visits"], row["sightings"], strict=True):
            U = s.propagator(layers, 5, k)
            np.testing.assert_allclose(
                (U @ x @ U.conj().T).diagonal().real,
                np.array(reference) / s.SCALE,
                atol=3e-9,
                rtol=0,
            )
    a, b = [saved["cases"]["arrival_" + k] for k in "BF"]
    assert a["first"] == b["first"] and a["second"] != b["second"]
    assert a["sightings"][:5] == b["sightings"][:5]
    assert a["sightings"][5][1] == b["sightings"][5][5] == s.SCALE
    saved.pop("cases")
    check.pop("cases")
    assert saved == check
