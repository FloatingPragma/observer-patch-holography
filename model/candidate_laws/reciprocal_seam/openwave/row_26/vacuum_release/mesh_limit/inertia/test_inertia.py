"""Independent frequency and path checks of the local spectral readers."""

from fractions import Fraction as Q
from itertools import product
import json
from math import exp
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.inertia import (
    measure as m,
    twist as t,
)


def test_scans_and_an_out_of_family_control():
    for n in (0, 1, 3, 4):
        four = np.cos(n * t.ANGLES)
        short = np.cos(n * np.arccos([1, -3 / 4, -2 / 5]))
        assert abs(t.curvature(four) - n * n) < 1e-13
        assert abs(np.dot([-113, -512, 625], short) / 21 - n * n) < 1e-13
    # A second harmonic would alias the fourth at the four standard angles.
    assert abs(t.curvature(np.cos(2 * t.ANGLES)) - 16) < 1e-13


def test_six_return_enumeration():
    # At a honeycomb vertex the permitted steps alternate in orientation.
    steps = np.array([[1, 1], [-1, 0], [0, -1]])
    returns = []
    for choices in product(range(3), repeat=6):
        path = np.cumsum(steps[list(choices)] * np.array([1, -1] * 3)[:, None], axis=0)
        if not np.any(path[-1]):
            returns.append(len(set(map(tuple, path))) == 6)
    assert len(returns) == 93 and sum(returns) == 6


def test_spectra_and_distinct_positive_releases():
    bank = json.loads((m.HERE / "readings.json").read_bytes())
    data = {(x["tag"], x["opening"]): x for x in bank["results"]}
    assert len(data) == 12
    for q in m.TAGS:
        triple, peaked = (data[q, k] for k in ("triple", "peaked"))
        assert triple["signed_kicks"] == peaked["signed_kicks"]
        assert triple["inverse_inertia"] == peaked["inverse_inertia"] > 0
        assert triple["uniform_ports"][0] != peaked["uniform_ports"][0]
        assert triple["uniform_ports"][1] == peaked["uniform_ports"][1]
        np.testing.assert_allclose(
            triple["direct"], 2 * np.array(peaked["direct"]), rtol=0, atol=2e-12
        )
        for name, shape in m.OPENINGS.items():
            x = data[q, name]
            assert abs(x["inferred_scale"] - q * q / 72) < 1e-9
            b = np.dot(shape, np.roll(shape, 2)) / np.dot(shape, shape)
            assert abs(x["inferred_correlation"] - b) < 1e-8
            np.testing.assert_allclose(x["predicted"], x["direct"], rtol=0, atol=2e-11)
            if not q or not b:
                assert not any(x["direct"])
            else:
                assert min(x["direct"]) > 0


def test_independent_source_and_probe_factors():
    readings = t.calculate()
    active, silent = [readings["sources"][s] for s in ("red_lower", "red_blue")]
    assert active["gap"] == silent["gap"] > 0
    assert silent["susceptibility"] == 0
    for name, source in readings["sources"].items():
        if name != "red_blue":
            assert abs(source["susceptibility"] - 16 * source["gap"]) < 1e-9
    prior = json.loads(
        (m.HERE.parents[1] / "retarded/probes/readings.json").read_bytes()
    )
    L = prior["unit_norm2"]
    for tag, p in (("lower", -3), ("colour", 1), ("vacancy", 0)):
        for key, shape in m.OPENINGS.items():
            row = readings["probes"][tag + "_" + key]
            b = Q(
                sum(i * j for i, j in zip(shape, shape[2:] + shape[:2])),
                sum(i * i for i in shape),
            )
            y = p * p * exp(-1.5 * p * p * L) * float(b)
            assert abs(row["susceptibility"] - y) < 2e-8
            assert row["coefficient"]["red_blue"] == 0
    for samples in readings["comparison_per_work"].values():
        for row in samples:
            assert abs(row["ratio"] - 1) < 0.018
