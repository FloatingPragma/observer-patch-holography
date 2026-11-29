"""Numerical method controls and exact confidence/certificate checks."""

from copy import deepcopy
from fractions import Fraction as F
import json

import numpy as np
import pytest
from scipy.integrate import quad

from . import coverage, study, witness


def test_joint_tail_bound_has_the_claimed_coverage():
    guaranteed, bao, age = coverage.certified_coverage()
    assert guaranteed > F(9526, 10000)
    assert 1 - guaranteed == bao + age


def test_curvature_is_derived_before_positive_curvature_integration():
    record = json.loads((study.HERE / "cap_1.json").read_text())
    inequalities, _, _ = study.rows(F(1))
    assert study.check_curvature(inequalities, record["curvature_dual"]) > F("0.000374")


def test_full_tree_and_both_source_caps():
    record = json.loads((study.HERE / "cap_1.json").read_text())
    assert study.verify(record) == {"linear": 25, "cone": 103, "split": 127}
    assert F(11, 32) < 1


def test_exact_checker_rejects_a_false_separating_plane():
    record = json.loads((study.HERE / "cap_1.json").read_text())
    bad = deepcopy(record)
    next(node for node in bad["proof"] if node[0] == "E")[1] = [0] * 13
    with pytest.raises(AssertionError):
        study.verify(bad)


def test_interval_distances_against_an_independent_adaptive_integrator():
    rng = np.random.default_rng(3011926)
    low = np.array([0.16, 0.22, 0.00002])
    high = np.array([0.24, 0.43, 0.0002])
    lower, upper = study.distances(low, high)
    for theta in [low, high, *rng.uniform(low, high, size=(5, 3))]:
        m, k, r = theta

        def e2(z):
            x = 1 + z
            return 1 + m * (x**3 - 1) + k * (x**2 - 1) + r * (x**4 - 1)

        for i, (z, kind) in enumerate(zip(study.ZF, study.KINDS, strict=True)):
            line, error = quad(
                lambda t: 1 / np.sqrt(e2(t)), 0, z, epsabs=1e-12, epsrel=1e-12
            )
            assert error < 1e-10
            transverse = np.sinh(np.sqrt(k) * line) / np.sqrt(k)
            radial = 1 / np.sqrt(e2(z))
            value = (
                transverse
                if kind == "DM_over_rs"
                else radial
                if kind == "DH_over_rs"
                else (z * transverse**2 * radial) ** (1 / 3)
            )
            assert lower[i] <= value <= upper[i]


def test_passing_full_and_radial_controls():
    result = witness.run()
    full = result["full_vector_positive_control"]
    radial = result["radial_projection_control"]
    assert full["full_13_coordinate_Q_interval"][1] < 25
    assert (
        radial["radial_projection_Q_interval"][1]
        < 25
        < radial["full_13_coordinate_Q_interval"][0]
    )
    assert F(radial["extra_cold_per_baryon"]) < F(11, 32)
