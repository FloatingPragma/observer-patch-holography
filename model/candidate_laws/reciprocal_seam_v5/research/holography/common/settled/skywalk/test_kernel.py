"""Finite tests of the nonspherical extension and two failures of identifiability."""

import json
from fractions import Fraction as F
from itertools import pairwise

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk import (
    kernel as k,
)


def test_matched_replay():
    data = k.stable(k.run())
    assert data == json.loads((k.HERE / "receipt.json").read_text())
    assert (
        data["registration"]["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    for item in data["moments"]:
        p = np.array(item["predicted_plus_xy"])
        k.close(item["admitted_x_xy"][1], p, 0.012)
        k.close(item["admitted_x_xy"][2], p * [-1, 1], 0.012)
    for row in data["reversible_panel_m4"].values():
        held = row["held"]
        assert held["predicted_two_hop_dipole"] > 0.05
        assert (
            abs(held["observed_two_hop_dipole"] - held["predicted_two_hop_dipole"])
            < 0.009
        )
        assert abs(held["pauli_scramble"]) < 0.009
        assert row["same_sign_defect"] == 1
        assert row["stopped_positive_source"]["total_outflow"] == 1


def test_action_gap_and_rate_obstruction():
    for m in range(1, 129):
        _, a, d, b = k.moments(m)
        assert (1 - a) / (3 * a) == (1 - d) / (1 + 4 * d) == F(1, m)
        dr = F(m, m + 4)
        br = F(m * (m - 1), (m + 4) * (m + 5))
        assert (1 - br) / (1 - dr) - (1 - b) / (1 - d) == F(m + 14, 10 * (m + 5))


def test_rim_and_drift():
    rng = np.random.default_rng(240)
    u = k.shells.angular(k.candidates(rng, 31))
    u[0] = [1, 0, 0]
    n = np.outer(k.clock(u), k.clock(u))
    for m in k.ORDERS:
        ticket = k.gate(u @ u.T, n, m)
        assert (ticket >= 0).all() and (ticket <= m * n + 1e-13).all()
        k.close(ticket[0], 0.0)
        k.close(ticket, ticket.T)
        k.cubature(m, u[:4])
    for v in u[1:]:
        inverse = np.eye(3) - np.outer(v, v)
        drift = inverse @ (-v / (1 - v @ v))
        k.close(-4 * v + drift, -5 * v)


def test_full_angular_response():
    bounds = []
    for m in (2, 4, 8, 16, 32, 64, 128):
        result = k.green(m)
        g = result["post_launch_first_six"]
        k.close(g[0], (1 - 1 / m) / 5)
        k.close(g[1], (m - 1) * (m - 2) / (m * (12 * m + 18)))
        bounds.append(result["L2_error_upper"])
    assert all(x > y for x, y in pairwise(bounds))
