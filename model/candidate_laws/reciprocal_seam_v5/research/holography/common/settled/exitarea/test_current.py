"""Independent stationary unit-flux sums and a nonreversible current control."""

import json
from fractions import Fraction as F

import numpy as np

from . import current as c


def test_replay():
    assert c.run() == json.loads((c.HERE / "result.json").read_text())


def test_marked_lists():
    reg, words, cuts, _ = c.opening()
    # Propagate independent starts through every layer and count actual exits,
    # retaining all intermediate positions. Test both field words and all clocks.
    for z in c.LABELS:
        for which in (346, 340):
            at, gates = c.release(reg, words[which], z)
            for radii in cuts.values():
                r = np.array([radii[i] for i in at])
                I = r <= radii[c.P]
                weights = np.ones(len(r))
                L = G = 0.0
                for M in gates:
                    joint = M * weights[None, :]
                    L += sum(sum(joint[:, i]) - joint[i, i] for i in np.flatnonzero(I))
                    G += np.sum(joint[:, I] * (r[:, None] ** 2 - r[I][None, :] ** 2))
                    weights = M @ weights
                u, v, _, _ = c.excursions((at, gates), radii)
                assert np.max(abs(weights - 1)) < 1e-13
                assert abs(u - L) + abs(v - G) < 1e-11


def test_excursion_telescope_even_for_one_way_nonuniform_cycle():
    # 0 -> 1 -> 2 -> 0 with rejection. Leave the unit ball after visiting 1.
    # One attempted launch per exposure from 0, 2 and 4 from 1 and 2.
    # Radii 0, 1/2, 3/2. Actual moved lengths 1/2, 1, 3/2 on this line.
    P = np.array([[0, 0, 0.25], [1, 0.5, 0], [0, 0.5, 0.75]])
    assert np.allclose(P @ np.array([1, 2, 4]), [1, 2, 4])
    H = np.linalg.inv(np.eye(2) - P[:2, :2].T)
    injection = P[:2, 2] * 4
    squared = injection @ H @ np.array([0.25, 0.5])
    gain = injection @ (H @ P[2, :2] * 2.25 - np.array([0, 0.25]))
    assert squared == 1.25 and gain == 2.25
    # The entire radial gain is neither the number of exits nor their time.
    assert gain == np.array([1, 2]) @ np.array([0.25, 1])


def test_constant_calibration_floor():
    raw = [9, 15, 21]
    best = F(10, raw[0] + raw[-1])
    errors = [best * x / 5 - 1 for x in raw]
    assert errors == [F(-2, 5), 0, F(2, 5)]
