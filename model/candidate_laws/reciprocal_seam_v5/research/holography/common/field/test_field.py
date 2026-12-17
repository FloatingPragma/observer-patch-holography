"""Replay exact certificates, detector banks and independent field predictions."""

import json

import numpy as np

from . import counts, menu, probe, reader, solo
from .check import LEAF, C, N, operation, trees


def test_exact():
    assert json.loads(json.dumps(probe.proof())) == reader.read("ranks")


def test_opening_and_unseen_counts():
    for held, name in [(False, "opening"), (True, "held")]:
        assert counts.draw(held) == reader.read(name)
        assert solo.draw(held, counts.local_copy) == reader.read("solo_" + name)


def test_predictions():
    assert reader.estimate() == reader.read("forecast")
    assert reader.assess() == reader.read("results")
    assert solo.predict() == reader.read("solo_forecast")
    assert solo.assess() == reader.read("solo_results")


def test_one_question_and_phase():
    panels = list(trees())
    for tree in panels:
        U = operation(tree)
        uniform = np.ones(N) / np.sqrt(N)
        np.testing.assert_allclose(U @ uniform, uniform, atol=1e-13)
        for t in range(9):
            assert (
                np.max(
                    abs(
                        abs(np.linalg.matrix_power(U, t)) ** 2
                        - abs(np.linalg.matrix_power(U.conj(), t)) ** 2
                    )
                )
                < 1e-13
            )
    routes = [(a, operation(a)) for a in panels]
    for station, expected in ((C, 7 / 60), (LEAF, 3 / 40)):
        rows = solo.panel(routes, station)
        pure = np.einsum("i,kij,j->k", uniform, rows, uniform)
        mixed = np.trace(rows, axis1=1, axis2=2) / N
        np.testing.assert_allclose(pure[:-1], mixed[:-1], atol=1e-12)
        np.testing.assert_allclose(pure[-1], expected, atol=1e-12)
    assert menu.effects(False).shape == (481, 225)
