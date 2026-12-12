"""Recompute rates and curvature from the conditional input laws."""

import json
from fractions import Fraction as F

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.capacity.weak import (
    read as w,
)


def test_receipt():
    assert w.run() == json.loads((w.HERE / "readings.json").read_bytes())


def test_held_modes_and_changed_gain():
    mu = w.inputs()
    for x in w.DIRECTIONS.values():
        known = w.bounds(mu, x)
        for s in (3, 5, 8, 11):
            for t in (-1 / 20, 1 / 20):
                r = w.compare(mu, x, s, t, 128)
                assert r["information"] >= r["frozen_rate"] - 1e-14 > 0
                for k in ("entropy", "fisher", "information", "frozen"):
                    assert abs(r["work_from_" + k] - float(F(known["work"]))) < float(
                        F(known[k + "_error"])
                    )
    # If the gain is halved, a decoder using the former gain misses by a factor of four.
    r = w.compare(mu, w.DIRECTIONS["work"], 8, step=w.A / 2)
    assert abs(r["work_from_information"] / 4 - 25 / 1224) > 0.015


def test_curvature():
    # Independent integration on a fixed y-grid rather than the Hermite nodes.
    mus = np.array([0, *w.inputs()], float)
    p = np.r_[1 - float(w.B.EPS), float(w.B.EPS) * np.tile([0.25, 1 / 12], 3)]
    for s in (3, 8, 11):
        z = np.linspace(-12, 12, 12001) * np.sqrt(s)
        kernels = np.exp(-((z[:, None] - mus) ** 2) / (2 * s)) / np.sqrt(2 * np.pi * s)
        for x in w.DIRECTIONS.values():
            du = np.r_[0, np.kron(np.asarray(x, float), [-0.5, 0.5])]
            for t in (-1 / 20, 1 / 20):
                weight = p + float(w.B.EPS) * t * du
                law = kernels @ weight
                U = (kernels @ du) / law
                derivative = (
                    (kernels @ (du * mus)) - U * (kernels @ (weight * mus))
                ) / (s * law)
                N = np.dot(law, U**2)
                L = s * np.dot(law, derivative**2)
                assert 0 < 1.997 * N < L
