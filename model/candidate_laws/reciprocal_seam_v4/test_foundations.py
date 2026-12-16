"""Checks tying the common harness to the booked hand and the completed write."""

from itertools import product
import json

import numpy as np

from model.evaluation.evaluate import carrier_checks
from model.executable_model import carrier
from . import booked_hand, candidate, foundations
from .dynamics import Sector


def test_spheres_and_controls():
    foundations.check(foundations.run(), json.loads(foundations.FILE.read_bytes()))


def test_both_public_interfaces_are_exercised(monkeypatch):
    # Mutating either adapter must change the corresponding live verdict.
    baseline = carrier_checks(candidate)
    assert {k: v["status"] for k, v in baseline.items()} == {
        "native_cell": "pass",
        "hermitian": "pass",
        "locality": "pass",
        "rotations": "pass",
        "rank_three_response": "pass",
        "federation": "partial",
        "seam_cptp": "pass",
    }
    original = booked_hand.generator

    def biased(cell):
        h = original(cell)
        h[0, 0] += 1
        return h

    monkeypatch.setattr(booked_hand, "generator", biased)
    monkeypatch.setattr(booked_hand, "response", biased)
    monkeypatch.setattr(
        candidate, "seam_kraus", lambda edge, e: foundations.seam_kraus(edge, e)[:-1]
    )
    broken = carrier_checks(candidate)
    for key in ("rotations", "rank_three_response", "seam_cptp"):
        assert broken[key]["status"] == "fail"


def test_clock_and_binary_mean_are_different_operations():
    c = carrier.cell()
    np.testing.assert_array_equal(booked_hand.generator(c), c.laplacian().toarray() / 2)
    # All sharp upper/vacancy inputs, including equal endpoints.
    for a, b in product((0, 4), repeat=2):
        edge = Sector(((0, 16),), {0: a, 16: b}, (0,))
        result = edge.distribution(1)
        assert np.isclose(sum(w[0] * p for w, p in result.items()), (a + b) / 2)
        assert len(result) == (1 if a == b else 2)
        if a != b:
            marked = sum(
                p * Sector(((0, 16),), {0: x, 16: y}, (0,)).distribution(1)[b, a]
                for (x, y), p in result.items()
            )
            assert np.isclose(marked, 0.5)
            assert np.isclose(edge.distribution(2)[b, a], 1)
