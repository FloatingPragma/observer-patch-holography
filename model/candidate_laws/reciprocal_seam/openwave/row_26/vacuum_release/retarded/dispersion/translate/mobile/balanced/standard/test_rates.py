"""Independent transfer through native openings, finite kicks and phase controls."""

import json
from math import factorial
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile.balanced.standard import (
    rates as a,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile.balanced import (
    test_four_stock as full,
)

r = a.r


def test_arbitrary_link_phases():
    rng = np.random.default_rng(234)
    for p in r.PROGRAMS:
        words, currents, _ = r.build(p)
        angles = {edge: rng.normal() for row in currents for edge in row}
        for w in words:
            for key, edge, _ in a.contacts(w):
                angles.setdefault(edge, rng.normal())
                for _, e, _ in a.contacts(dict(key)):
                    angles.setdefault(e, rng.normal())
        phase = np.array(
            [sum(q * angles[e] for e, q in row.items()) for row in currents]
        )
        loops = []
        for face in r.FACES:
            vertices = list(map(tuple, 3 * np.array(face) + r.m.MESH.V))
            loops.append(
                sum(
                    (1 if x < y else -1) * angles[tuple(sorted((x, y)))]
                    for x, y in zip(vertices, vertices[1:] + vertices[:1], strict=True)
                )
            )
        M, _ = a.moments(angles)
        # The forward residual is fixed by the independently accumulated writes.
        increments = a.phases(p) @ loops
        envelope = np.exp(1j * (increments[None, :] - increments[:, None]))
        W, _ = a.moments()
        dressed = M * np.exp(1j * (phase[None, :] - phase[:, None]))
        np.testing.assert_allclose(dressed, W * envelope, atol=5e-13, rtol=0.0)
        h, _ = full.columns(words, angles)
        np.testing.assert_allclose(h.conj().T @ h, M[2], atol=2e-14)


def test_kicks_and_clock():
    pulse = np.array([1, 3, -4])
    cal = r.instrument()
    mu = cal["mobility"]
    matrices, _ = a.moments()
    for p in r.PROGRAMS:
        for cov in (a.blank(), a.covariance(96, 0), a.covariance(128, -2)):
            omega = pulse @ a.derivatives(matrices, p, cov)[0]
            left, right = np.exp(-0.5 * np.diag(cov)) / r.V
            speed = mu * (2 * left**9 + 2 * left + 4 * right)
            for k in [-5.0, 1.5, 8.0]:
                observed = pulse @ a.derivatives(matrices, p, cov, k)[0]
                v = speed * np.sin(k / 8)
                if np.array_equal(cov, a.blank()):
                    np.testing.assert_allclose(
                        v, full.full({}, lambda x: 0 * x, k, p)[1], atol=1e-15
                    )
                np.testing.assert_allclose(
                    observed,
                    omega * np.sqrt(1 - (v / speed) ** 2),
                    atol=1e-13,
                    rtol=0.0,
                )


def test_calibrated_injection():
    radial = a.covariance(96, 0)
    left, right = np.exp(-0.5 * np.diag(radial)) / r.V
    chi = a.weights()[1] * (2 * left**9 + 2 * left + 4 * right) / 8
    for setting, p in enumerate(r.PROGRAMS):
        for f in (-0.03, 0.03):
            M, _ = a.moments(force=f)
            snap = a.derivatives(M, p, radial)[0]
            pred, price = a.predict(snap, setting, chi)
            ref = r.summary(r.instrument(), np.diag(radial - a.blank()) * r.K**2)
            np.testing.assert_allclose(
                [pred, price],
                [ref["acceleration"][setting] - chi * f, f],
                atol=1e-14,
                rtol=0.0,
            )
            snap = a.derivatives(M, p, a.blank())[0]
            pred, price = a.predict(snap, setting, a.weights()[1])
            np.testing.assert_allclose(
                pred, full.full({}, lambda x: f * x, 0, p)[2], atol=1e-14, rtol=0.0
            )


def test_finite_reading_and_hold():
    rec = a.report()
    a.verify(rec, json.loads((a.HERE / "readings.json").read_text()))
    amps, mu, eta, gamma = a.weights()
    centres = []
    for i, row in enumerate(rec["finite_96"]):
        h = row["h"]
        np.testing.assert_allclose(
            row["errors"],
            [(12 * t) ** 5 / factorial(5) for t in (h, 2 * h)],
            rtol=1e-15,
            atol=0.0,
        )
        x, y = np.array(row["means"])
        slopes = (8 * x - y) / (12 * h * amps[4:7] * amps[5:8])
        np.testing.assert_allclose(
            slopes,
            rec["readings"]["0"]["96"]["settings"][i]["rates"],
            atol=5e-15,
            rtol=0.0,
        )
        assert row["bias"] < 8.5e-12
        centres.append(slopes @ np.array([1, 3, -4]))
    numerical = 2.5 * mu / (7 * eta - 2 * gamma)
    assert 16 * 8.5e-12 * numerical < 1.8e-12
    assert abs(numerical * (centres[0] - centres[1]) + 1.3337471e-9) < 1e-15
    assert min(rec["unique_exits"]) >= 4
    for row in rec["readings"]["0"].values():
        for setting in row["settings"]:
            assert setting["fractional"][0] > 0 > setting["fractional"][1]
            assert setting["third_beat"] > 13.0
    for b, s in rec["radial_secants"].values():
        assert b["direct"] == 0 > b["from_rates"]
        assert 1.9 < s["direct"] / s["from_rates"] < 2.1
