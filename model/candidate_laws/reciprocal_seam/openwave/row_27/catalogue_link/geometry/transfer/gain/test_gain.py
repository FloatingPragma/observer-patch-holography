"""Independent phase integration, local sensitivity and indistinguishable rates."""

import json
from fractions import Fraction as Q
from math import asin, exp, sqrt

import numpy as np
from numpy.polynomial.hermite import hermgauss
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.transfer.gain import (
    read as r,
)


def receipt():
    return json.loads((r.HERE / "readings.json").read_text())


def test_receipt():
    assert r.run() == receipt()


def test_both_gates():
    _, links, _, C, A = r.chart()
    # Independent electric covariance using seam rather than face eigenmodes.
    k, V = np.linalg.eigh(np.asarray(C * A.inv() * C.T, dtype=float))
    k = np.where(k > 1e-10, k, 0)
    sigma = np.sqrt((V**2) @ np.sqrt(k / (1 - k / 36)) * 9)
    sample, weights = hermgauss(20)
    for case in receipt()["results"]:
        q = 4 - case["placement"]
        for i, pair in enumerate(r.SITES):
            s = sigma[links.index(tuple(sorted(pair)))]
            g = (1025 / 1024 if i and case["injected_right_change"] else 1) / 108
            for j, sign in enumerate([1, -1]):
                x = -1 + sign + sqrt(2) * s * sample
                unshifted = np.exp(-1j * g * x**2)
                shifted = np.exp(-1j * g * (x + q) ** 2)
                for t, mode in enumerate([1, -1j]):
                    p = abs(unshifted + mode * shifted) ** 2 / 4
                    assert (
                        abs(
                            p @ weights / sqrt(np.pi) - case["banks"][i][j][t] / r.SCALE
                        )
                        < 5.1e-10
                    )


def test_non_gaussian_and_lost_visibility():
    for q in [3, 4]:
        for g in (r.GAMMA, r.CHANGED * r.GAMMA):
            banks = [
                r.bank(
                    sum(
                        p * r.phasor(x, q, s, g, 0, offset=2.8)
                        for x, p in ((0, 0.4), (1, 0.3), (8, 0.3))
                    )
                )
                for s in (1, -1)
            ]
            assert abs(r.decode(q, *banks) - float(g)) < 3e-10
    with pytest.raises(ValueError):
        r.decode(4, r.bank(0j), r.bank(0j))


def test_scale_ambiguity_and_station_change():
    h, energy = Q(1, 3), Q(1, 36)
    assert h * energy == r.GAMMA
    for sign in (-1, 1):

        def read(interval, price):
            return r.bank(r.phasor(-1, 3, sign, interval * price, 6))

        assert read(h, energy) == read(h * r.CHANGED, energy / r.CHANGED)
        assert read(h * r.CHANGED, energy) == read(h, energy * r.CHANGED)
    base, altered = receipt()["results"][1:]
    assert base["banks"][0] == altered["banks"][0]
    assert abs(altered["right_over_left"] - float(r.CHANGED)) < 1e-7
    floor = exp(-2 * float(4 * r.CHANGED * r.GAMMA) ** 2 * 9 * sqrt(18))
    assert floor > 0.89
    # Compare two measured sign differences.
    assert 4 * asin(2 * sqrt(2) * 8e-6 / 0.89) < 1 / 9216
