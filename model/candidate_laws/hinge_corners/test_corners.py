"""Cross-check the replay, fitted operator, frequency and fixed edge profile."""

import json
from pathlib import Path
import numpy as np
from flint import fmpz_mat
import pytest

from . import read, edge
from .kernel import release, contacts


def saved(stem):
    return json.loads(Path(__file__).with_name(stem + ".json").read_text())


def test_cross_sphere():
    receipt = read.survey()
    assert receipt == saved("observations")
    assert receipt["0"]["means"] == 1380
    a, b = receipt["2"]["fit"][:2]
    assert np.array_equal(a, -625 * np.eye(3, dtype=int))
    assert np.array_equal(b, 26 * np.eye(3, dtype=int) + 4)
    assert receipt["3"]["learned"]["triples"] == 25600
    assert receipt["3"]["equal"]["contrasts"] == 15
    assert receipt["control"]["learned"]["contrasts"] == 4


def test_bad_inputs():
    with pytest.raises(ValueError, match="majority"):
        read.decode(np.array([[[[0, 10, 20]]]]), 10)
    with pytest.raises(ValueError, match="Underdetermined"):
        edge.fit_even([0] * 4)
    s, b, _ = release(0, 14130241, 5)
    b[1, 0, 0, 0] += 1
    with pytest.raises(ValueError, match="gain"):
        read.recover(s, b, False)


@pytest.mark.parametrize("level", range(4))
def test_visible_edge(level):
    x = edge.measure(level)
    assert x == saved("gap")[level]
    if not level:
        assert x["dimension"] == 0
        return
    assert x["rules"] == [["38", "-625"]]
    assert (x["dimension"], x["even_hits"], x["odd_hits"]) == (20, 240, 280)
    assert x["zero_even_hits"] == 12 * x["odd_only"]


def test_independent_nullity_and_profile():
    # Build the whole map including the zero-sum constraints via the
    # actual shared corner names, bypassing sparse elimination.
    s, b, _ = release(1, 14130245, 13)
    n = s.n_homes
    a = fmpz_mat(4 * n, 3 * n)
    for h in range(n):
        for i, v in enumerate(s.homes[h]):
            a[3 * n + h, 3 * h + i] = 1
            for k, g in enumerate(s.across[h]):
                corners = s.homes[g].tolist()
                j = corners.index(v) if v in corners else (int(s.back[h, k]) + 2) % 3
                a[3 * h + i, 3 * int(g) + j] = int(np.sign(b[0, h, i, k]))
    assert 3 * n - a.rank() == 20

    peer, corner, back = [v[:, :, 0] for v in contacts(s, False)]
    launch = abs(b[0, peer, corner, back]) // 5
    k_launch = np.roll(launch, 1, axis=1) - np.roll(launch, -1, axis=1)
    z = read.recover(s, b, False)
    for w in edge.detectors(s, b[0]):
        initial = np.sum(w * launch)
        rotated = np.sum(w * k_launch)
        # Take powers of
        # sqrt(22)+i sqrt(3) in a real integral basis by stepping twice.
        c, u = 1, 0
        for t in range(0, len(z), 2):
            assert np.sum(w * z[t]) == (c + 22 * u) * rotated
            c, u = 19 * c - 66 * 2 * u, 2 * c + 19 * u
            assert np.sum(w * z[t + 1]) == c * initial
