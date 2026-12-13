"""A signed comparison with no location postselection and independent cycle checks."""

from itertools import permutations
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v4.runner import check
from model.candidate_laws.reciprocal_seam_v4.dynamics import Sector
from model.candidate_laws.reciprocal_seam_v4.research.release import study


def test_replay():
    check(
        study.run(), json.loads(Path(__file__).with_name("readings.json").read_bytes())
    )
    partial = study.trace("v4")
    s, launch = study.source()
    assert min(partial[:14, 0]) == pytest.approx(0.94740127230309)
    assert np.flatnonzero(partial[:, 0] < 0.94)[0] == 22
    assert np.flatnonzero(partial[:, 0] < 0.5)[0] == 314
    # Full path comparison computed instead by exchanging the two occupied
    # addresses, using the middle address as a relay if required.
    a, b = s.swaps
    p = np.arange(len(s.words))
    for i, word in enumerate(s.words):
        if word[0] == 0:
            p[i] = a[i]
        elif word[1] == 0:
            p[i] = b[i]
        else:
            p[i] = a[b[a[i]]]
    for n in (0, 1, 2, 13, 22, 37, 131, 314):
        v = s.evolve(n, launch[:, 0])
        assert (1 - np.vdot(v, v[p]).real) / 2 == pytest.approx(
            partial[n, 0], abs=1e-12
        )


def test_all_six_terminal_phases_and_wrong_schedule():
    # Multiply relative phase by 12 so only integer distances enter.
    whole = study.trace("whole")
    gap = np.resize([0, -1, -3, -4, -3, -1], len(whole))
    np.testing.assert_allclose(whole[:, 0], np.cos(gap / 24) ** 2, atol=2e-13, rtol=0)
    np.testing.assert_allclose(whole[:, 1], 1 - whole[:, 0], atol=2e-13, rtol=0)
    np.testing.assert_allclose(whole[:, 2], 0.5, atol=2e-13, rtol=0)
    assert whole[2, 3] == 0 and whole[2, 4] == 0
    assert whole[6, 4] == pytest.approx(1)
    assert study.trace("extra_visit")[37, 0] == pytest.approx(0.012594691406335)
    assert study.trace("idle")[37, 0] < 0.001


def test_one_charge_echo_across_orderings():
    # Charge at owner 0 initially, with exterior −3 at 0. All other
    # labels are vacancies. Each layer pays the whole tree electric cost.
    for n in range(2, 7):
        for tree in nx.nonisomorphic_trees(n):
            if max(dict(tree.degree()).values()) > 3:
                continue
            for edges in permutations(tree.edges):
                s = Sector(
                    edges, {k: (5 if k == 0 else 0) for k in tree}, [0] * (n - 1)
                )
                ids = np.arange(n)
                at = ids.copy()
                cost = np.zeros(n, dtype=int)
                expected = np.sum(np.square(s.fluxes)) * len(s.layers)
                for _ in range(n):
                    for layer in s.layers:
                        for k in layer:
                            at = s.swaps[k, at]
                        cost += np.square(s.fluxes).sum(axis=1)[at]
                np.testing.assert_array_equal(at, ids)
                assert np.all(cost == expected)
