"""The first extra C bit distinguishes exterior support from conditional entropy."""

import json
from math import log

import numpy as np

from . import fork as f
from . import fork_action


def entropy(freq):
    return -sum(x * log(x) for x in np.ravel(freq) if x > 0)


def test_one_exterior_bit():
    f.registration()
    f.primary()
    # Disclose only the primary trits and C's later yes/no. Retain both collars.
    trials = f.law.primary((0, 0, 0, 0, 6), f.EDGES, (0,) * 4)
    table = np.zeros((4, 3, 3, 2))
    for (word, fields, tape), amp in trials.items():
        if fields[0]:
            continue
        i = word.index(4)
        d = tape[2][2] + int(word[f.D] == 4)
        c = tape[3][2] + int(word[f.C] == 4)
        release = f.law.release({(word, fields, tape): 1}, f.EDGES, 3)
        for (end, _, _), z in release.items():
            table[i, d, c, int(end[f.C] == 4)] += abs(amp * z) ** 2
    np.testing.assert_allclose(table.sum(axis=(1, 2, 3)), 0.125, rtol=0, atol=1e-13)
    table *= 8
    p = json.loads(fork_action.OUT.read_bytes())["strict"]["first_E_escape"]
    assert 0.49 < p < 0.5
    gamma = (1 - p) / 4 + p * p / 2
    r = np.array([(1 - p) / 4, gamma, 0.5 + p * (1 - p) * (0.5 - p), 0.0])
    np.testing.assert_allclose(
        table[:, :, :, 1].sum(axis=(1, 2)), r, rtol=0, atol=1e-13
    )
    assert table[f.D, :, :, 1].sum() == 0
    support = table.sum(axis=0) > 0
    assert support.any(axis=2).sum(axis=1).tolist() == [2, 1, 1]
    assert support.sum(axis=(1, 2)).tolist() == [4, 2, 1]

    def readings(t):
        weights = np.array([0.25, 0.25 + t, 0.25, 0.25 - t])
        joint = np.einsum("i,ijkl->jkl", weights, table)
        inside = joint.sum(axis=(1, 2))
        extra = entropy(joint) - entropy(joint.sum(axis=2))
        assert abs(extra - weights @ [entropy([v, 1 - v]) for v in r]) < 1e-13
        return np.array(
            [
                entropy(inside),
                inside @ np.log([2, 1, 1]),
                inside @ np.log([4, 2, 1]),
                extra,
            ]
        )

    _, old, new, extra = readings(0.0)
    assert abs(new - old - 0.75 * log(2)) < 1e-13
    assert 0.5 * log(2) < 0.40807910 < extra < 0.40807912 < new - old
    np.testing.assert_allclose(
        readings(0.125) - readings(-0.125),
        [0, 0, log(2) / 4, entropy([gamma, 1 - gamma]) / 4],
        rtol=0,
        atol=1e-13,
    )
