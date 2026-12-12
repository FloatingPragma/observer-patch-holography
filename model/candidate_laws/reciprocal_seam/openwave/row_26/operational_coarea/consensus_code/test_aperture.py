"""Independent checks of the marked face acquisition and its alternatives."""

from fractions import Fraction as Q
from itertools import product
import json
from math import isclose, log

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.consensus_code.instrument import (
    HERE,
    balance,
    enroll,
    neighbourhood,
    ordering,
    regional_input,
    release,
    rest_tree,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.consensus_code.optics import (
    collider,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.consensus_code.stock_transfer import (
    independent_tilt,
    ticket,
)


def snapshot():
    return json.loads((HERE / "measurements.json").read_text())


def test_posterior_and_unconditional_area():
    data = snapshot()
    for p in data["panels"]:
        t = p["stock_transfer"]
        assert len(t["runs"]) == 3
        for obs in t["runs"]:
            # Without the strict trigger, the closed-slot lottery never changes.
            a = Q(obs["aperture_hexagons"])
            x = Q(obs["conditional_fraction"])
            n = sum(obs["accepted"])
            total = 3 * t["trials_per_mask"]
            assert a * n + (total - n) == Q(5, 3) * total
            assert x + a == 2
            assert Q(obs["regional_energy"]) - Q(2629, 168) == Q(965, 84) * x


@pytest.mark.collider
def test_independent_launch_inversion():
    """Use sparse seam intersections, with no face-area metadata in the estimator."""
    build, _, _ = collider()
    for p in snapshot()["panels"]:
        x = p["center"]
        w, _ = release(1 if x == 59 else 2, x)
        for k, m in enumerate(p["optical"]["masks"]):
            c = build(enroll(w, x, m["closed"]), observer=x)
            index = {
                (int(a), int(b)): j for j, (a, b) in enumerate(zip(c.seam_a, c.seam_b))
            }
            for case, units in zip(
                p["optical"]["loop_tests"], m["receipts"], strict=True
            ):
                i = index[tuple(case["receiver"])]
                loop = np.zeros(c.S, dtype=int)
                for a, b, sign in case["launch"]:
                    loop[index[a, b]] = sign
                assert loop[i] == 0
                div = np.zeros(c.owners)
                np.add.at(div, c.seam_a, loop)
                np.add.at(div, c.seam_b, -loop)
                assert not np.any(div)
                weight = -c.C[i].toarray().ravel() * (c.C.T @ loop)
                assert np.flatnonzero(weight).tolist() == [m["face"]]
                assert (
                    2 * weight.sum() / units
                    == m["area_in_pilot_units"]
                    == (1 if k == 0 else 2)
                )


def test_hidden_colour_and_herald():
    data = snapshot()
    for p in data["panels"]:
        for k, v in enumerate(p["decoder"]["records"]):
            slots = 1 if k == 0 else 2
            assert v["full_words"] == 7**slots
            assert v["load_only"] == v["charge_only"] == 3**slots
            assert max(map(int, v["residual_size_histogram"])) == 3**slots
    assert not isclose(data["controls"]["any_birth_slope_nats"], log(7))
    assert not isclose(
        data["ordinary"]["entropy_gain"], data["neutral"]["entropy_gain"]
    )


@pytest.mark.collider
def test_same_charge_control():
    """At a fixed mask relocate 17 units of material energy with no flux changes."""
    build, _, _ = collider()
    w, _ = release(1, 59)
    peers = ordering(w, 59, 0)
    outer = neighbourhood(w, 59, peers)
    c = build(enroll(w, 59, peers[1]), observer=59)
    paths = rest_tree(c, 59, peers)
    for j in range(7):
        words = [(0, b, j) for b in (0, 4)]
        assert len({ticket(59, peers, outer, 1, u) for u in words}) == 2
        left, right = [
            balance(59, peers, paths, *regional_input(59, peers, outer, 1, u))
            for u in words
        ]
        assert left == right
        assert (
            ticket(59, peers, outer, 1, words[0])
            - ticket(59, peers, outer, 1, words[1])
            == 17
        )


def test_conditioned_energy_for_all_tilts():
    # The coefficients of t and t² vanish for the normalized conditional means.
    w, _ = release(1, 59)
    peers = ordering(w, 59, 0)
    outer = neighbourhood(w, 59, peers)
    B, C = independent_tilt()
    for k in range(3):
        labels = list(product(range(1 if k == 0 else 7), range(7)))
        E = {u: ticket(59, peers, outer, k, (0, *u)) for u in labels}
        prior = sum(E.values()) / len(E)
        for coef in (lambda b, c: B[b] + C[c], lambda b, c: B[b] * C[c]):
            assert sum(coef(*u) * (E[u] - prior) for u in labels) == 0
