"""Check the receiver inversion, material parity and separate field energies."""

import json
from fractions import Fraction as Q
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total import (
    read as r,
)


def test_enumeration_and_moments():
    data = json.loads((r.HERE / "readings.json").read_bytes())
    assert r.run() == data
    field = data["cases"]["matched"]
    y = [Q(z) + d for z in field["receiver"] for d in (0, Q(-1, 3))]
    profiles = field["directions"]
    # A held linear combination, including the second, field-null direction.
    for a, b in ((Q(1), Q(0)), (Q(0), Q(1)), (Q(-1, 3), Q(2, 5))):
        rule = [b - a, -2 * b, b + a]
        shifts, p, d = r.detector.reference(rule, y)
        for s in (6, 8, 10):
            blank = r.detector.folded(s)
            prob = np.array([np.roll(blank, x) for x in shifts])
            law = p @ prob
            gradient = d @ prob
            decoder = (p[:, None] * prob) / law
            entropy = gradient @ (-np.log(law))
            uncertainty = -np.sum(d[:, None] * prob * np.log(decoder))
            assert abs(entropy + uncertainty) < 1e-12
            assert abs(5 * s * entropy / 2 - float(a * Q(25, 1224))) < 0.00005
            k = np.arange(len(blank))
            midpoint = (k - len(k) // 2 + 0.5) / 204
            m, n = r.invert(*(gradient @ midpoint**j for j in (2, 3)))
            assert abs(m - float(a)) < 1e-10 and abs(n - float(b)) < 1e-9
            predicted = np.array(
                [
                    float(m * float(Q(t)) + n * float(Q(w)))
                    for t, w in zip(
                        profiles["cross"]["electric_profile"],
                        profiles["field_null"]["electric_profile"],
                        strict=True,
                    )
                ]
            )
            waves = np.array(
                [
                    list(map(lambda x: float(Q(x)), z))
                    for z in field["stationary_voltages"]
                ]
            )
            pulse = np.array(
                [7 / 3 if x == [r.A, r.B] else -1 / 3 for x in data["electric_bonds"]]
            )
            E = np.array(rule, float) @ ((waves + pulse) ** 2 - waves**2) / 72
            np.testing.assert_allclose(E, predicted, atol=1e-11, rtol=0)


def test_exchange_after_wait():
    # Spectral control retaining every known contact. Only unknown face columns
    # are omitted from this independent covariance calculation.
    pp = next(
        p for p in r.price.send.m.source_data()[1] if p["ids"][:2] == [77348, 77458]
    )
    C = np.array(
        [
            [int(a == k) - int(b == k) for k in range(len(pp["ids"]))]
            for a, b in zip(pp["left"], pp["right"], strict=True)
        ]
    )
    K = (6 * C / np.array(pp["corners"])) @ C.T
    e = next(i for i, t in enumerate(pp["taps"]) if [t[0], t[3]] == [r.A, r.B])
    lam, U = np.linalg.eigh(K)
    active = lam > 1e-10
    theta = np.arccos(1 - lam[active] / 18)
    weights = U[e, active] ** 2 / 4
    data = json.loads((r.HERE / "readings.json").read_bytes())
    for name, case in data["cases"].items():
        rho = []
        for v in map(Q, case["source"]):
            stat = float(((v + 3) ** 2 - v * v) / 36) - sum(weights)
            time = np.arange(3)
            z = np.exp(
                -1j * time * stat / 3
                + (np.exp(-1j * np.outer(time, theta)) - 1)
                @ (weights / (3 * np.sin(theta)))
            )
            rho.append(z.real / 2)
        for key, slope in case["directions"].items():
            dc = np.array(slope["weights"]) @ rho
            assert (
                abs(dc[0]) < 1e-14
                and abs(dc[1]) <= float(Q(slope["one_count_odd_change_bound"])) + 1e-14
            )
            if name == "matched" and key == "cross":
                lo, hi = map(Q, data["matched_central_odd_at_two"])
                assert lo < dc[2] < hi
            if name == "matched" and key == "field_null":
                assert -0.000024 < dc[1] < -0.000022
