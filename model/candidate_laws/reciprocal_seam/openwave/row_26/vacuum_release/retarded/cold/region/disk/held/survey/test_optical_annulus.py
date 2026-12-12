"""Closure checks independent of the relative-entropy eigensolver."""

import json
import numpy as np
from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.survey import (
    compare as m,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.ticks.flash import (
    pulse,
)


def test_receipt_and_real_flights():
    data = m.run()
    m.verify(data, json.loads((m.HERE / "readings.json").read_text()))
    shots = data["pulse"]
    expect = pulse([0, 0], m.OFFSETS, m.WINDOW)[:, 1:]
    actual = np.array(shots["numerators"]) / (9 ** np.arange(1, m.WINDOW + 1))
    np.testing.assert_allclose(actual, expect, rtol=0, atol=1e-15)
    assert shots["first_nonzero"] == [1, 1, 2, 2, 2]


def test_hand_by_local_commutator():
    # Causal electric write at its original face. The two-lag phase
    # measures the commutator on this same address, in units of 2κ.
    for k in [8, 16]:
        local = pulse([k, 0], [[k, 0]], 2)[0, 1:] / 36
        np.testing.assert_allclose(local, [-1 / 18, -11 / 162], atol=1e-15)
        for lag, target in enumerate(m.hand(192), 1):
            observed = m.analyzer(192, k, lag)
            np.testing.assert_allclose(
                observed["phase"], local[lag - 1], atol=1e-13, rtol=0
            )
            np.testing.assert_allclose(
                observed["visibility"], target["visibility"], atol=1e-13, rtol=0
            )


def test_mass_length_and_hidden_geometry():
    row = m.estimate(384)
    a, b = row["radii"]
    np.testing.assert_allclose(
        np.pi * np.square([a, b]) * 2 / np.sqrt(3), [241, 931], rtol=1e-13
    )
    mu = row["eta_mass_length"]
    target = row["eta_area"]
    for key in ("inward", "moved", "hidden"):
        r = row[key]
        np.testing.assert_allclose(r["area"], target, rtol=1e-12)
        np.testing.assert_allclose(r["light"] + r["release"], target, rtol=1e-12)
    assert row["inward"]["release"] < 0 and row["hidden"]["release"] > 0
    np.testing.assert_allclose(row["hidden"]["light"], 0, atol=1e-10)
    assert (
        245 < row["min_entropy_error"] < 246
        and 0.028 < row["eta_min_optical_max"] < 0.029
    )
    # Independent finite differentiation of the actual annular volume
    # minus the Euclidean volume with its two measured areas.
    for shift in (0, 0.03, -0.04):
        for sign in (-1, 1):

            def experiment(e):
                def areal(r):
                    return r + e * (shift * r * r / b + mu * (1 - sign) / 2)

                def proper(r):
                    return (1 + 2 * e * shift * r / b) / np.sqrt(
                        1 - 2 * e * mu / areal(r)
                    )

                volume = quad(lambda r: areal(r) ** 2 * proper(r), a, b)[0]
                return volume - (areal(b) ** 3 - areal(a) ** 3) / 3

            step = 2e-5
            np.testing.assert_allclose(
                (experiment(step) - experiment(-step)) / (2 * step), target, rtol=1e-8
            )


def test_frustum():
    rng = np.random.default_rng(904)
    # Radius relabelling and an arbitrary common fractional clock error.
    R = np.asarray([m.area_radius(k) for k in m.STATIONS])
    d = np.diff(R)
    weights = (R[1:] ** 2 + R[1:] * R[:-1] + R[:-1] ** 2) / 3
    w = rng.normal(size=len(R))
    L = rng.normal(size=len(d))
    x = rng.normal(size=len(R))
    baseline = weights @ (L - np.diff(x))
    for c in [0, -0.07, 0.6]:
        radar = L + np.diff(w) + c * d
        radius = x + w + c * R
        np.testing.assert_allclose(
            weights @ (radar - np.diff(radius)), baseline, rtol=1e-13
        )
