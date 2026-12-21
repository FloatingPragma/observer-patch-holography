"""Checks of the field step and the one-pair controls."""

import pytest
import numpy as np
from ..unison_induction import law as induction
from ..unison_induction.slot import phase
from ..unison_crossing.release import Coil
from ..unison_crossing.shuttle import Shuttle
from ..unison_loom.connection import H, Y
from .law import settle, Work
from .release import Free, route, score


@pytest.mark.parametrize("arm", ("minus", "plus", "neutral"))
def test_energy_identity(arm):
    q = Work.charges[arm]
    u = np.array([np.exp(0.7j * q)])
    field = Work(np.array([2, 1]), np.array([1, 0]), np.random.default_rng(42), arm, np.array([[0, 1]]))
    for c in (-3.7, -1.0, 0.0, 1.1, 4.9):
        final = np.diag(np.exp((0.7 + H * c) * np.diag(Y)))[None]
        v = phase(final, q)
        amplitudes = field.transfer(u, final)
        for j in [-1, 0, 1]:
            if abs(j - q) > 1:
                continue
            change = (j - q) ** 2 - j**2
            # Reinsert the flux phase that close() supplies.
            mat = np.array(
                [amplitudes(0, 1, 1, 1, 1, change), amplitudes(0, -1, 1, 1, 1, -change)[::-1]]
            ).T
            D = np.diag(np.exp(0.5j * H * np.array([j * j, (j - q) ** 2])))

            def half(x):
                return np.array([[1, 1j * x[0].conjugate()], [1j * x[0], 1]]) / np.sqrt(2)

            np.testing.assert_allclose(D @ mat, half(v) @ D @ half(u), atol=1.0e-12)
            np.testing.assert_allclose(mat.conj().T @ mat, np.eye(2), atol=1.0e-12)
            delta = ((c + j - q) ** 2 - (c + j) ** 2) / 2
            assert abs(mat[1, 0]) ** 2 == pytest.approx(np.cos(delta / 6) ** 2, abs=1.0e-12)


def test_seven_transfers():
    for arm in ("minus", "plus"):
        row = route(settle(0, 2000571, arm, fixture=Shuttle(0)), arm)
        assert row["crossings"] == 7


def test_free_score_rejects_the_coil_opening():
    sample = settle(0, 2000571, fixture=Coil(0))
    with pytest.raises(ValueError, match="one-pair launch"):
        score(sample, "work", "minus")


def test_single_pair_and_bound():
    found = set()
    for seed in range(29801000, 29801024):
        sample = induction.settle(0, seed, fixture=Free())
        r = score(sample, "induction", "minus")
        found.add(r["limit"])
        assert r["predicted"]
        neutral = score(settle(0, seed, "neutral", fixture=Free()), "work", "neutral")
        assert neutral["target"]
    assert found == {True, False}
