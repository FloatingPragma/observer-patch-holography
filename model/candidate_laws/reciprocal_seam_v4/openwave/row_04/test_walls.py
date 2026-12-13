"""Check the endpoint equations, raw guide and discriminating controls."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import walls as w


def test_read():
    d = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())
    check(w.read(), d)
    for stop in [*d["raw"], d["aligned"]]:
        assert stop["4"][0] > 0.99834
        assert min(stop["4"]) > 0.99643
        assert min(stop["6"]) > 0.99928
        assert min(stop["8"]) > 0.99959
    assert max(d["residue"]) < 0.018375
    raw = d["reports"]
    diff = np.subtract(raw["centre_stop"], raw["centre_start"])
    assert diff[1] < -0.99 and diff[2] > 0.97
    losses = 200 * (1 - 0.99643) + 400 * d["preparation_radius"]
    assert min(-diff[1], diff[2]) - losses > 0.22
    assert min(raw["close"][:3]) > 0.9983 and raw["close"][3] < 0.505


def test_one_gate_and_the_two_end_ratios():
    h, k = sp.symbols("h k")
    i = sp.I
    stay, swap = (1 - i) / 2, (1 + i) / 2

    def z(h):
        return (h - 1) * (h - 1 - i) / (h * (h - i))

    def odd(h):
        return (h - 1 - i) / h

    def mu(h):
        return (h - 1) / h

    def ghost(h):
        return mu(h) * (odd(h) - 1) / z(h)

    def collision(h, k):
        return (stay + swap * odd(h)) * (swap + stay * odd(k)) - odd(k)

    def phase(h):
        return mu(h) ** 2 / z(h)

    a = 1 + i - h
    assert sp.cancel(stay + swap * odd(h) - mu(h) * odd(h) / z(h)) == 0
    assert sp.cancel(swap + stay * odd(h) - mu(h)) == 0
    assert sp.cancel(collision(h, k) + w.incoming(h, k) * collision(k, h)) == 0
    assert sp.cancel(phase(a) - phase(h)) == 0
    assert sp.cancel(z(a) * z(h)) == 1
    assert sp.cancel(-ghost(h) / ghost(a) - (h - i) / (h - 1)) == 0


def test_unconverted_step_against_whole_pair_permutation():
    # Equal occupied neighbours have phase one. The changed control has phase -i.
    wire = w.path.step.wire()
    prefix = w.prefix(wire["priorities"])
    assert len(prefix) == 11 and sum(map(len, prefix)) == 664
    got = w.launch()
    ref = got.copy()
    for bonds in wire["layers"]:
        w.turns(got, bonds)
        for j in bonds:
            perm = np.arange(w.N)
            perm[j : j + 2] = [j + 1, j]
            a, b = perm[w.X], perm[w.Y]
            x, y = np.minimum(a, b), np.maximum(a, b)
            ref = (ref + 1j * ref[y * (y - 1) // 2 + x]) / (1 + 1j)
    np.testing.assert_allclose(got, ref, atol=1e-13, rtol=0)


def test_joint_private_and_compact_readout():
    from ...dynamics import Sector
    from . import polarized as p

    chart = w.path.step.wire()
    walls = json.loads(Path(w.__file__).with_suffix(".json").read_bytes())
    colour = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    for key in ("archive_sha256", "manifest_sha256", "seed", "release"):
        assert chart[key] == colour[key]
    assert walls["manifest_sha256"] == colour["manifest_sha256"]
    balance = p.neutralize(chart)
    check(balance, {k: colour[k] for k in balance})
    assert colour["held_lowers"] == 68 and colour["held_colours"] == 4
    assert chart["holders"][:1] + chart["holders"][-1:] == [4174, 175]
    # Two orthogonal logical words. Every one-contact pattern follows
    # exactly the same positional column in both words, with zero write.
    i, j = chart["holders"][:2]
    for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):
        for mark in (2, 3):
            x, y = (mark if a else 1), (mark if b else 1)
            v = Sector([(i, j)], {i: x, j: y}, [0])
            assert v.words[v.swaps[0, 0]] == (y, x)
            assert not v.electric.any()
    detector = p.detector(2)
    check(detector, colour["colour"][1])
    for bit, case in enumerate(detector["x_words"]):
        for key, rate in (("encoded", 1), ("copied_colour", 0.5)):
            joint = np.array(case[key]).reshape(2, 2)
            for axis in (0, 1):
                np.testing.assert_array_equal(joint.sum(axis), [0.5, 0.5])
            correct = np.trace(joint[:, ::-1] if bit else joint)
            assert correct == rate
            for stop in walls["raw"]:
                assert min(stop["4"]) * correct > 0.99643 * rate
    # Retain all trials. Wrong signs or long separations give score zero.
    r = walls["reports"]
    loss = 200 * (1 - 0.99643) + 400 * walls["preparation_radius"]
    for j, sign in ((1, -1), (2, 1)):
        assert sign * (r["centre_stop"][j] - r["centre_start"][j]) - loss > 0.22
