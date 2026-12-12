"""Check the tree reduction, projective signs, and complete history probabilities."""

from itertools import permutations
import json

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.history import (
    monitor as a,
)


def test_colours_with_both_electric_records():
    for labels in [(5, 1, 2), (5, 3, 3)]:
        words = sorted(set(permutations(labels)))
        for angles in ((0.7, -0.9), (0.0, 1.23)):
            injection = np.zeros((len(words), 3), complex)
            for k, w in enumerate(words):
                i = w.index(5)
                injection[k, i] = np.exp(4j * sum(angles[:i])) / np.sqrt(len(words) / 3)
            for i, swap in enumerate([a.S, a.T]):
                full = np.zeros((len(words), len(words)), complex)
                for k, w in enumerate(words):
                    t = a.k.swap_term(w[i], w[i + 1])
                    j = words.index(w[:i] + (t.left, t.right) + w[i + 2 :])
                    full[j, k] = np.exp(1j * t.flux * angles[i])
                a.m.band.close(full @ injection, injection @ swap)
                a.m.band.close(full @ full, np.eye(len(words)))


def test_finite_sector_discriminator():
    S, T = map(lambda z: sp.Matrix(z.astype(int)), (a.S, a.T))
    identity = sp.eye(3)
    p, q = (identity - S) / 2, (identity - T) / 2
    u = sp.ones(3) / 3
    z = (1 + sp.I * sp.sqrt(8)) / 3
    rotate = (identity + (z - 1) * p) * (identity + (sp.conjugate(z) - 1) * q)
    assert sp.simplify((identity - q) * rotate * (identity - p)) == u
    assert sp.simplify(q * rotate * p) == sp.zeros(3)
    assert sp.simplify(rotate.adjoint() * rotate) == identity
    assert sp.trace(p * q) == sp.Rational(1, 4)
    assert sp.trace((identity - u - p) * (identity - u - q)) == sp.Rational(1, 4)
    assert sp.trace((identity - u - p) * q) == sp.Rational(3, 4)


def test_stocks_and_histories():
    saved = json.loads(a.RESULT.read_bytes())["readings"]
    for name, rho in a.triplets().items():
        row = saved[name]
        D = row["D"]
        p = (1 + D) / 2
        e = 1 - p
        a.m.band.close(a.probabilities(rho, 0, True), [2 * e / 3, e / 3, p, 0])
        a.m.band.close(row["after_at_8"], (5 - 2 * D) / 18)
        repeat = [
            np.trace(y).real for x in a.readout(rho, a.S) for y in a.readout(x, a.S)
        ]
        a.m.band.close(repeat, [e, 0, 0, p])
        for n in range(6):
            x = a.probabilities(rho, n, False)
            a.m.band.close(x[0], e * (2 + 4.0 ** (-n)) / 3)
            full = a.probabilities(rho, n, True)
            h = -full[full > 0] @ np.log(full[full > 0])
            a.m.band.close(h - row["ordinary"][n], a.history(D, n)["hidden"])


def test_radii_and_finite_differences():
    for r in (1, 2, 4, 42, 48, 55):
        assert a.horizon(r) == 4 * r + 1
    saved = json.loads(a.RESULT.read_bytes())
    d = saved["readings"]["inside"]["D"]
    for row in saved["slopes"].values():
        for r, record in row["windows"].items():
            n = saved["layers"][r] - 1

            def probe(x):
                obs = a.history(d + x * row["D"], n)
                return np.array(
                    [obs["conditional"], obs["conditional"] + obs["prefix"]]
                )

            eps = 1e-5
            np.testing.assert_allclose(
                (probe(eps) - probe(-eps)) / (2 * eps),
                [record["conditional"], record["full"]],
                atol=1e-8,
                rtol=0,
            )
    assert abs(saved["slopes"]["half_minus_middle"]["D"]) < 1e-14
    w = saved["slopes"]["high_minus_same_address"]["windows"]
    for left, r in ((1, 2), (42, 48), (48, 55)):
        ratio = (r * w[str(r)]["conditional"] - left * w[str(left)]["conditional"]) / (
            r * r - left * left
        )
        a.m.band.close(ratio, 4 * a.binary(0.25) * (a.m.S - 1) / 3)
