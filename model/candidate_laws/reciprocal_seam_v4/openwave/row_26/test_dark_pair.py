"""Steady blind pair checked at the native charged and neutral cuts."""

from itertools import combinations
import numpy as np

from ..row_23.neutral_balance import B, F, ID, Q, WORDS
from . import dark_pair as pair
from .local_price import histories
from .probe_guide import advance, gates, open_guide, registration


def test_real_and_imaginary_readers():
    pair.certificate()
    z = pair.arms()
    np.testing.assert_allclose(z.conj().T @ z, np.eye(2), atol=1e-14)
    for site in range(1, 7):
        for marks in ((0,), (1,), (0, 1), (1, 2)):
            assert not (pair.X @ histories(site, marks) @ pair.Y).imag.any()
    for u in (ID, B):
        for i, j in combinations(range(6), 2):
            mask = np.array([w[i] == w[j] == 4 for w in WORDS])
            assert np.vdot((u @ pair.X)[mask], (u @ pair.Y)[mask]).imag == 0
    assert np.vdot(pair.X, Q @ pair.Y) == 0
    blank = [w[0] == w[1] == w[4] == 0 for w in WORDS]
    assert np.vdot(pair.X[blank], pair.Y[blank]) == 1 + 1j
    # Read 0 at slot 2, preserve that answer, and advance one full BA.
    empty = np.array([w[1] == 0 for w in WORDS])
    first = (abs(z[empty]) ** 2).sum(0)
    second = F @ (z * empty[:, None])
    back = F @ (z * ~empty[:, None])
    diff = (abs(second[~empty]) ** 2).sum(0) - (abs(back[empty]) ** 2).sum(0)
    np.testing.assert_allclose(first, 0.5, rtol=0, atol=1e-14)
    np.testing.assert_allclose(
        diff, np.array([-1, 1]) / (3 * np.sqrt(56)), rtol=0, atol=1e-14
    )


def test_complement_on_all_visitor_locations():
    sheet = registration()["1235"]
    for tag in (1, 5):
        s, _, launch, w = open_guide(sheet, [3], [tag])
        ids = {tuple(word): i for i, word in enumerate(w)}
        flip = np.array(
            [ids[tuple(tag if k == tag else 4 - k for k in row)] for row in w]
        )
        assert np.array_equal(launch[flip], launch[:, ::-1])
        assert np.array_equal(np.array(s.fluxes)[flip], s.fluxes)
        for swap in s.swaps:
            assert np.array_equal(np.array(swap)[flip], flip[swap])
        live = launch @ pair.arms()
        for gate in gates(s) * 5:
            live = advance(gate, live)
            laws = (w == tag).T @ (abs(live) ** 2)
            np.testing.assert_allclose(laws[:, 0], laws[:, 1], rtol=0, atol=2e-14)
