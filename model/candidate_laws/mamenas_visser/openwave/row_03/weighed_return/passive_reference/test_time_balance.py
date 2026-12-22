import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.passive_reference import (
    bench,
)
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.passive_reference.time_balance import (
    HERE,
    N,
    retained,
)

DATA = json.loads((HERE / "time-balance.json").read_bytes())


def test_order_selects_only_the_independent_optical_standard_even_across_calibration_uncertainty():
    eps = DATA["two_arm_quadrature_difference_radius"]
    for lab in DATA["labs"]:
        for p, r in lab["ports"].items():
            assert list(r["optical_clock_order_matches"]) == [p + "/012"]
            for key, row in r["readings"].items():
                lo, hi = lab["optically_calibrated_standards"][key.split("/")[0]]
                radius = (hi - lo) / 2
                x = row["max_quadrature_disagreement"]
                assert (x + radius < eps) if key == p + "/012" else (x - radius > eps)
                for arm in row["orders"]:
                    for order in arm.values():
                        assert all(sum(b) == bench.SHOTS for b in order["counts_XY"])


def test_retained_native_comparison_has_cold_ground_and_exact_eight_step_limit():
    rng = np.random.default_rng(143)
    stock = rng.normal(size=3) + 1j * rng.normal(size=3)
    stock /= np.linalg.norm(stock)
    rho = np.outer(stock, stock.conj())
    bottom = np.diag([0, 0, 1])
    x = rho
    for _ in range(N):
        joint = retained(np.kron(x, bottom))
        x = np.trace(joint.reshape(3, 3, 3, 3), axis1=1, axis2=3)
    assert np.allclose(x, bottom + (rho - bottom) / 2**N, atol=1e-13)
    for lab in DATA["labs"]:
        for r in lab["ports"].values():
            cold = r["retained_cold_store"]
            assert (
                sum(
                    cold[
                        "first_store_axial_positive_then_residual_axial_positive_all_cold"
                    ]
                )
                == bench.SHOTS
            )
            assert abs(cold["inclusive_ordinal_excess"] - 1) < 2 * math.sqrt(
                bench.LOG / (2 * bench.SHOTS)
            )
            assert abs(cold["stored_ordinal_excess"] - (1 - 2 ** (-N))) < 2 * math.sqrt(
                bench.LOG / (2 * bench.SHOTS)
            )
            assert r["maximum_word_phase_change"] < 2e-15
            assert (
                r["same_word_lift_excess_above_cold"]
                > 200
                > r["principal_source_excess_above_cold"]
            )
