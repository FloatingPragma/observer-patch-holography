"""Independent single-interval check by integrating the incoming electric distribution."""

import cmath
from fractions import Fraction as F
import json
from math import asin, exp, sqrt

import numpy as np
import pytest

from . import measure as m

SOURCE = json.loads(m.opening.OUT.read_text())["source"]
R = json.loads(m.OUT.read_text())


def test_replay():
    m.check_readings(m.run(SOURCE), R)
    for row in R["preparations"]:
        assert row["stationary"][0] == "1/12"
        assert row["predicted_gap"] == row["measured_gap"]
        assert row["common_incident_and_site_offsets"] == row["estimated"]
        assert abs(row["mismatch_start"] - 5 / 48) < 1e-10
        assert abs(row["receiver_only_gap"] - row["measured_gap"] - 1 / 12) < 1e-10
    assert R["single_rest_energy"] is None


def test_electric_average():
    for row in R["preparations"]:
        s = m.Instrument(SOURCE, row["mask"])
        c, _, a = s.chart.matrices()
        # SVD of the area-weighted curl, independently of the propagated displacement.
        U, lam, _ = np.linalg.svd(c / np.sqrt(a), full_matrices=False)
        cov = (U * (9 * lam / np.sqrt(1 - lam**2 / 36))) @ U.T
        labels = m.t.SITES
        D = np.array([[int(x == i) - int(y == i) for x, y in s.links] for i in s.sites])
        cases = [(v["path"], v["xy"]) for v in row["bank"]["pairs"].values()]
        cases += [(m.RING, row["bank"]["loop"]), ([0, 1, 2], row["held"])]
        for path, rates in cases:
            if path[0] == path[-1]:
                plus = (6, 8, 10)
                transfer = 3
            elif path[-1] == 2:
                plus = m.SUPPLIERS
                transfer = 3
            else:
                plus = [k for k in (1, 5, 6, 0 if path[0] != 2 else 2) if k != path[0]]
                transfer = 4
            q = np.zeros(len(s.sites))
            for j in plus:
                q[s.sites.index(labels[j])] = 1
            q[s.sites.index(labels[path[0]])] = -3
            w = np.zeros(len(s.links))
            for i, j in zip(path, path[1:]):
                x, y = labels[i], labels[j]
                w[s.links.index(tuple(sorted((x, y))))] += transfer * (
                    1 if x < y else -1
                )
            for reading in rates:
                g = np.linalg.lstsq(D, q, rcond=None)[0]
                phase = -(2 * g @ w + w @ w) / 108
                v = exp(-2 * (w @ cov @ w) / 108**2)
                assert abs(v * cmath.exp(1j * phase) - m.xy(reading)) < 1e-11
                assert v > 0.78
                q += D @ w
                w = -w


def test_arbitrary_common_asymmetric_pulse():
    s = m.Instrument(SOURCE, 63)
    # A non-centred and non-Gaussian classical mixture with matching reverse copies.
    forward = s.bank(bias=2, site_cost=F(1, 17))
    backward = s.bank(bias=-1, site_cost=F(1, 17))

    def blend(x, y):
        return (0.3 * np.array(x) + 0.7 * np.array(y)).tolist()

    for k, r in forward["pairs"].items():
        r["xy"] = blend(r["xy"], backward["pairs"][k]["xy"])
    forward["loop"] = blend(forward["loop"], backward["loop"])
    assert np.allclose(
        m.decode(forward), [1 / 108, 1 / 12, 329075 / 1735572], rtol=0, atol=1e-10
    )
    with pytest.raises(ValueError):
        m.half_angle([[0.5, 0.5], [1, 0.5]])


def test_resolution():
    angle = asin(2 * sqrt(2) * 0.001 / 0.78)
    assert (9 / 16 * (64 / 54 + 6) + 3) * angle < 0.026 < 1 / 24
    assert 3 / 16 * (abs(3 * 48 - 96) / 54 + 12) * angle < 1 / 96
