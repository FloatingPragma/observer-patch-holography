"""Reconstruct unconditional probabilities and charge contrasts on the two-line family."""

import json
from pathlib import Path

import numpy as np

from . import steady_charge as c

BANK = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def form(rates):
    a, b, u, v = np.asarray(rates) / c.s.UNIT
    z = u - (a + b) / 2 - 1j * (v - (a + b) / 2)
    return np.array([[a, z], [z.conjugate(), b]])


def floor(a):
    return np.linalg.eigvalsh(a)[0]


def test_profile():
    c.verify(c.read(), BANK)
    assert len(BANK["stops"]) == 4
    # Worst-case probability error 3e-6 on any input to the two columns.
    # Scored charges have magnitude <=2, and 4x covers reconstructing the form.
    for stop in BANK["stops"]:
        for name, lower in [("N", 0.0105), ("P", 0.0141)]:
            panel = stop[name]
            a = form(panel["passed"])
            assert floor(a) > lower + 12e-6
            m = [form(x) for x in panel["minority"]]
            assert min(map(floor, m)) > 0.0007 + 12e-6
            assert np.linalg.norm(sum(m) - a) < 1e-8
            q = [form(x) / 3 for x in panel["enclosed_thirds"]]
            err = 36e-6
            if name == "N":
                assert np.linalg.norm(q[4]) < 1e-8
                assert floor(q[0] - 0.008 * a) > err
                assert floor(-q[2] - 0.40 * a) > err
                assert floor(-q[3] - 0.34 * a) > err
                assert floor(q[1] - q[2] - 0.32 * a) > 60e-6
                assert floor(q[4] - q[3] - 0.34 * a) > 60e-6
            else:
                assert np.linalg.norm(q[4] - a) < 1e-8
                assert floor(q[0] - 0.11 * a) > err
                assert min(floor(y - 0.03 * a) for y in q) > err


def test_charge_and_pair_tags():
    # Check both colour readout and cut signs, including all three placements.
    data, v = c.s.source()
    w, _, _, cuts = data
    q = np.asarray(c.s.p.e.m.Q)[w]
    np.testing.assert_array_equal(np.diff(cuts, axis=1, prepend=0), q)
    swaps, det = c.s.p.e.projection()
    even = np.eye(5)
    for k in [4, 2, 0]:
        even = even @ (np.eye(5) + swaps[k]) / 2
    tag = c.l.receiver()
    assert np.linalg.norm(even - np.outer(tag, tag)) < 1e-13
    assert np.linalg.norm(even @ det) < 1e-13
    assert np.linalg.norm(even @ v.reshape(-1, 5, 2)) > 1
    # A uniform draw of the 81 passing layouts gives the
    # same total and three passing triples but zero central mean on N.
    mask = (w[:, 9] == 4) & (((w[:, :9].reshape(-1, 3, 3) == 1).sum(2) == 2).all(1))
    assert mask.sum() == 81
    assert not q[mask, :9].sum(0).any()
