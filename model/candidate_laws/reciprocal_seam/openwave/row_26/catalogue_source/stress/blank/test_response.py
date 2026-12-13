"""Numerical Gaussian integration is a control for the uniform rational bounds."""

from fractions import Fraction as F
import json

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.blank import (
    response as b,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.opening import (
    phase,
)


def test_inputs():
    assert phase.p.send.m.matches(phase.HERE / "phases.json", phase.data())
    assert phase.p.send.m.matches(phase.HERE / "readings.json", phase.p.run())
    assert json.loads(json.dumps(b.run())) == json.loads(
        (b.HERE / "readings.json").read_bytes()
    )


def test_entropy():
    nodes, weights = np.polynomial.hermite.hermgauss(96)
    weights /= np.sqrt(np.pi)
    eps = float(b.EPS)
    mu = np.asarray(b.inputs()[0], dtype=float)
    p = np.tile([1 / 4, 1 / 12], 3)
    for s in (6, 7, 8, 9, 10):
        z = nodes * np.sqrt(2 * s)
        kernels = np.exp((z[:, None] * mu - mu**2 / 2) / s)
        base = 1 - eps + eps * (kernels @ p)
        log0 = -(z**2) / (2 * s) - np.log(2 * np.pi * s) / 2
        for case in b.run()["slopes_per_active_fraction"].values():
            u = np.kron(case["x"], [-0.5, 0.5])
            tilt = kernels @ u
            score = -np.dot(weights, tilt * log0)
            actual = -np.dot(weights, tilt * (log0 + np.log(base)))
            assert abs(score - 18 * float(F(case["work"])) / s) < 1e-12
            assert abs(actual - score) < float(F(case["error"]))
            entropy_lo, entropy_hi = [float(F(v)) for v in case["entropy_bounds"]]
            assert entropy_lo < actual < entropy_hi
        # A fair mixture of the two balanced signs has even density.
        # Its signed tilt is odd, hence the entropy derivative vanishes.
        even = 1 - eps + eps * (kernels[:, 2] + kernels[:, 3]) / 2
        odd = kernels[:, 2] - kernels[:, 3]
        assert abs(np.dot(weights, odd * (log0 + np.log(even)))) < 1e-13
        assert abs(np.dot(weights, odd * z) + 3) < 1e-13


def test_reversal_calibration():
    _, patches, _ = phase.p.send.m.source_data()
    patch = next(x for x in patches if x["ids"][:2] == [77348, 77458])
    e = next(
        i
        for i, t in enumerate(patch["taps"])
        if [t[0], t[3]] == [1360241572, 1360241575]
    )
    left, right = map(np.array, (patch["left"], patch["right"]))
    for cut in [False, True]:
        unit = np.eye(len(patch["corners"]))
        C = unit[left] - (right[:, None] >= 0) * unit[right]
        if cut:
            C[right < 0] = 0
        eigen, modes = np.linalg.eigh((6 * C / np.array(patch["corners"])) @ C.T)
        pos = eigen > 1e-9
        w = modes[e, pos] ** 2
        lams = eigen[pos]
        costs = []
        for h in (1 / 3, 1 / 6):
            angles = np.arccos(1 - h * h * lams / 2)
            omega = np.sin(angles) / h
            var = 9 * w @ (lams / omega)
            c = np.exp((w / (4 * omega)) @ (np.exp(-1j * angles) - 1))
            assert abs(var + 72 / h**2 * np.log(abs(c))) < 1e-10
            costs.append(var)
        assert 6 < costs[0] < 10
        assert 0 < costs[1] < costs[0]


def test_disjoint():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.blank import (
        outside,
    )

    assert outside.run() == json.loads((b.HERE / "disjoint.json").read_bytes())
    # At each of six contacts evaluate the weighted entropy directly,
    # keeping each static baseline in the mixture.
    nodes, weights = np.polynomial.hermite.hermgauss(96)
    weights /= np.sqrt(np.pi)
    data = outside.run()
    for case, x in b.DIRECTIONS.items():
        actual = 0.0
        for s, tap in zip([3, 4, 8, 16, 24, 32], data["contacts"], strict=True):
            mu = np.array([float(F(t)) for t in tap["shifts"]])
            z = nodes * np.sqrt(2 * s)
            kernels = np.exp((z[:, None] * mu - mu**2 / 2) / s)
            base = 1 + float(b.EPS) * (kernels @ np.tile([1 / 4, 1 / 12], 3) - 1)
            tilt = kernels @ np.kron(x, [-0.5, 0.5])
            logp = np.log(base) - z**2 / (2 * s) - np.log(2 * np.pi * s) / 2
            actual -= s * np.dot(weights, tilt * logp) / 8
        job = data["slopes"][case]
        assert abs(actual - float(F(job["work"]))) < float(F(job["error"]))
