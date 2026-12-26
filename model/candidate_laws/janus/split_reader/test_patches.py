"""Exact detector limits and independent replay of the Collider sequence."""

import numpy as np
from numpy.testing import assert_array_equal as equal

from . import patch_replay as trial
from . import patches


def test_all_centres():
    graph, design, rings = trial.calibrate()
    missing = []
    for h in range(80):
        nearby, left, pivots, z = patches.local_system(design, h)
        matrix = design[nearby, :10].reshape(100, 80)
        equal((left @ matrix[:, pivots]) % patches.P, np.eye(len(pivots)))
        if np.any(rings[:, h]):
            assert z is None
            continue

        assert z is not None
        missing.append(h)
        assert np.count_nonzero(z == 1) == np.count_nonzero(z == -1) == 6
        equal(design[nearby] @ z, 0)
        equal(rings @ (design @ z), 0)
        for i in graph[h]:
            # Even every inward bearing at the centre misses this distinction.
            equal((design[h, 1:]*design[i, :-1]) @ z, 0)
            for j in graph[i]:
                if j == h:
                    continue
                # One of the neighbouring listener's two other bearings suffices.
                bearing = design[i, 5]*design[j, 4]
                assert abs(bearing @ z) == 1
        if h == 3:
            pair = {frozenset(np.flatnonzero(z == s)) for s in (-1, 1)}
            assert pair == {frozenset(trial.L), frozenset(trial.R)}
    assert len(missing) == 20
    # The inversion uses a prime field. Check primality without a library.
    assert patches.P > 80 and all(patches.P % i for i in range(2, 1001))


def test_pooled_memory_dimensions():
    _, design, rings = trial.calibrate()
    operators = rings @ design.transpose(1, 0, 2)
    assert len(patches.eliminate(operators[:4].reshape(-1, 80))[1]) == 40
    assert len(patches.eliminate(operators[:3].reshape(-1, 80))[1]) == 35


def test_short_records_predict_whole_books():
    assert not set(patches.PANELS[0]) & set(patches.PANELS[1])
    rows = [trial.measure(*spec) for spec in trial.TRIALS]
    assert trial.verify(rows) == "245b2aa76cfe3963c648d0dfd22a9e1ce1000c8c97b110810a2742f9bc51efec"
