"""Check the frequency gains against independently retimed stationary branches."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm

from . import proper_response as r


def test_receipt_and_precision():
    bank = r.read()
    r.check(bank, json.loads(Path(r.__file__).with_suffix(".json").read_bytes()))
    for name, sign in (("hidden_plus", 1), ("hidden_minus", -1)):
        panel = bank["trials"][name]
        expected = sign * np.array([[-3, 4], [4, -3]]) / 28
        for i, row in enumerate(panel["controls_AB"]):
            np.testing.assert_allclose(row["pilot"], [0.75, 0.25], rtol=0, atol=1e-14)
            np.testing.assert_allclose(
                row["odd_derivatives"], expected[:, i], rtol=0, atol=1e-13
            )
            np.testing.assert_allclose(
                np.array(row["receiver"])[..., 0], 1 / 3, rtol=0, atol=1e-14
            )
        eps = 1e-4
        entry_error = (16 + 2 / 7) * eps / (0.5 - 2 * eps)
        low = np.linalg.svd(panel["entropy_derivative"], compute_uv=False)[-1]
        assert (low - 2 * np.log(9 / 8) * entry_error) / np.sqrt(2) > 0.00243


def test_whole_branch_derivatives():
    # All four roots of the retimed sweep occur in the six permutations of 123.
    visits = r.l.a.layer_matrices()
    odd = r.l.observables()[:2]
    ids = [k for k, w in enumerate(r.l.a.WORDS) if len(set(w)) == 3]
    g = np.pi / 4

    def projectors(t, j):
        a, b = [expm(-2j * (g + t * (i == j)) * x) for i, x in enumerate(odd)]
        f = b @ a
        z = np.linalg.eigvals(f[np.ix_(ids, ids)])
        roots = [
            np.mean(z[np.abs(z - p) < 1e-3])
            for p in [1, (np.sqrt(7) - 3j) / 4, (-np.sqrt(7) - 3j) / 4, -1]
        ]
        out = []
        for p, n in zip(roots[:3], [10, 8, 8], strict=True):
            v = r.EYE / n
            for q in roots:
                if p != q:
                    v = v @ (f - q * r.EYE) / (p - q)
            out.append(v)
        return np.array(out)

    for j in (0, 1):
        t = 1e-5
        derivative = (projectors(t, j) - projectors(-t, j)) / (2 * t)
        for rho, target in zip(
            r.l.d.branches(r.l.d.setup(visits)[0]), derivative, strict=True
        ):
            a, b = r.integer(rho, visits, j)
            pulse = np.eye(2)[j] * r.PHI
            trial = r.run(rho, visits, pulse) - r.run(rho, visits, -pulse)
            np.testing.assert_allclose(
                trial, (a - b) * np.sin(2 * r.PHI), atol=1e-14, rtol=0
            )
            np.testing.assert_allclose(
                np.einsum("k,kij->ij", r.WEIGHTS, a - b), target, atol=2e-10, rtol=0
            )
            # On either mixed branch neither one of the two delays suffices.
            if np.linalg.norm(target) > 0.01:
                assert min(np.linalg.norm(rho1 - target) for rho1 in a - b) > 0.05


def test_marking_and_feedback():
    for u, swap in zip(
        r.l.a.layer_matrices(),
        [r.EYE - 2 * x for x in r.l.observables()[:2]],
        strict=True,
    ):
        for phi in [0, 0.2, -0.2]:
            ideal = np.cos(phi) * r.EYE + 1j * np.sin(phi) * swap
            for op in r.channel(u, phi):
                np.testing.assert_allclose(
                    op, u[0, 0] ** 4 * ideal / np.sqrt(2), atol=1e-14, rtol=0
                )
            marked = list(r.channel(u, phi, True))
            np.testing.assert_allclose(
                sum(k.conj().T @ k for k in marked), r.EYE, atol=1e-14, rtol=0
            )


def test_common_area_uses_both_hidden_preparations():
    import sympy as sp

    bank = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())["trials"]
    ell = np.log(9 / 8)
    response = ell * np.array([[-3, 4], [4, -3]]) / 28
    for name, sign in [("hidden_plus", 1), ("hidden_minus", -1)]:
        np.testing.assert_allclose(
            bank[name]["entropy_derivative"], sign * response, rtol=0, atol=1e-13
        )
    gain = sp.symbols("ell", positive=True)
    mat = gain * sp.Matrix([[-3, 4], [4, -3]]) / 28
    area = sp.Matrix(2, 2, sp.symbols("c:4"))
    plus, minus = (area + mat).det(), (area - mat).det()
    assert sp.expand((plus + minus) / 2 - area.det() + gain**2 / 112) == 0
    assert sp.simplify((plus - minus) / 2 - mat.det() * (mat.inv() * area).trace()) == 0

    # Sharp limitation with different volume kernels.
    example = mat * sp.diag(1, -1)
    assert example.det() == gain**2 / 112
    assert (example + mat)[:, 1].is_zero_matrix
    assert (example - mat)[:, 0].is_zero_matrix
    common, opposite = sp.Matrix([1, 1]), sp.Matrix([1, -1])
    assert mat * common == gain * common / 28
    assert mat * opposite == -gain * opposite / 4

    # Operator error from the two calibrated receivers at the stated precision.
    eps = 1e-4
    err = 2 * ell * (16 + 2 / 7) * eps / (0.5 - 2 * eps)
    assert err < 0.000768
    assert (ell / 28 - err) / np.sqrt(2) > 0.00243
    assert (ell / 4 - err) / np.sqrt(2) > 0.02027
    bound = ell / 4
    assert (ell**2 / (112 * (bound + ell / 4)) - err) / np.sqrt(2) > 0.00094
