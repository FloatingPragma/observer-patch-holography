"""Bulk operator identities, independent sign products, dates and overlap control."""

import json

import numpy as np
import pytest
import sympy as sp

from . import mark_dates as m


def test_translation_and_reflection_exact_laurent_identities():
    z = sp.symbols("z", nonzero=True)
    a, c = (1 - sp.I) / 2, (1 + sp.I) / 2
    even = sp.Matrix([[a, c], [c, a]])
    odd = sp.Matrix([[a, c / z], [c * z, a]])
    F = odd * even
    Q = sp.Matrix(
        [
            [(z + 1 / z) / 2 - 1, sp.I * (1 - 1 / z)],
            [sp.I * (z - 1), 1 - (z + 1 / z) / 2],
        ]
    )
    diff = sp.Matrix([[0, 1 - 1 / z], [z - 1, 0]])

    def K(x):
        return x.subs(sp.I, -sp.I)

    def star(x):
        return K(x).T.subs(z, 1 / z)

    def zero(x):
        assert x.applyfunc(sp.simplify) == sp.zeros(2)

    H = diff * star(odd) / a
    zero(H + star(H) - 2 * Q)
    zero(Q * F - F * Q)
    velocity = -star(F) * z * F.diff(z)
    zero((velocity * Q + Q * velocity) / 2 - (F - star(F)) / sp.I)
    zero(star(even) * K(Q) * even + Q)
    zero(star(even) * K(F) * even - star(F))


def test_local_sign_scores_on_all_columns():
    size = 20
    _, F, _, L = m.forms(size)
    phases = np.array([1, 1j])
    for form in (m.hermitian(F), m.hermitian(-1j * F), L):
        reconstructed = np.zeros_like(form)
        for setting, score in enumerate(m.parts(form)):
            # Project the paired axis signs onto exactly one colour 2.
            axes = (
                phases[(np.arange(size) // max(setting - 1, 1)) % 2]
                if setting >= 2
                else np.ones(size)
            )
            if setting == 0:
                reconstructed += np.diag(score.diagonal())
                continue
            for i in range(size):
                for j in range(i + 1, min(size, i + 3)):
                    x = axes[i] * np.conj(axes[j])
                    weight = (score[i, j] / x).real
                    reconstructed[i, j] += weight * x
                    reconstructed[j, i] += weight * x.conjugate()
        np.testing.assert_allclose(reconstructed, form, atol=1e-14)


def test_same_stops_against_hidden_sign_trials():
    saved = json.loads(m.OUT.read_text())
    for fresh, old in zip(m.report()["trials"], saved["trials"], strict=True):
        for item, receipt in zip(
            fresh["appointments"], old["appointments"], strict=True
        ):
            for version in (item, receipt):
                result = m.recover(version["records"], version["stop"])
                np.testing.assert_allclose(
                    [result["price"], result["energy"]],
                    fresh["signs"],
                    atol=1e-8,
                    rtol=0,
                )
                for key, value in result.items():
                    assert value == pytest.approx(version[key], abs=1e-9)
    earlier, _, later, _, plus, minus = [r["appointments"][0] for r in saved["trials"]]
    assert earlier["price"] == pytest.approx(later["price"], abs=1e-9)
    assert earlier["correction"] == pytest.approx(-later["correction"], abs=1e-9)
    assert later["energy"] / earlier["energy"] == pytest.approx(17 / 15, abs=1e-10)
    assert plus["date"] - minus["date"] > 0.00013
    assert plus["energy"] - minus["energy"] > 3.4
