"""Audit the arm-to-bearing join, two insertion ports and exchange without assigned signs."""

from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_exchange as f


def test_all_registered_turns_on_both_fillings():
    g = f.frame.group()
    ops = f.frame.matrices()
    u, v = f.selected(4), f.selected(16)
    pair = f.ports(u, v)[0]*sqrt(58)
    blank = f.arms.blank()
    extension = f.words.blank()
    assert not (blank[0].keys() & extension[0].keys())
    assert len(blank[0])+len(extension[0]) == len(blank[1])+len(extension[1])+1 == 1337
    for j, p in enumerate(g.dest):
        assert f.parity(p) == 1
        charged = f.arms.transfer(p)
        neutral = f.words.transfer(p)
        assert charged["steps"] == 2221110 and neutral["steps"] == 9715
        assert charged["squares"] == 9072465270
        at, sign = f.signed_images(j, 1)
        np.testing.assert_array_equal(at, p)
        np.testing.assert_array_equal(sign, ops[j, at, np.arange(30)])
        at, sign = f.signed_images(j, 2)
        left, right = p[f.LEFT], p[f.RIGHT]
        np.testing.assert_array_equal(f.LEFT[at], np.minimum(left, right))
        np.testing.assert_array_equal(f.RIGHT[at], np.maximum(left, right))
        np.testing.assert_array_equal(sign, ops[j, left, f.LEFT]*ops[j, right, f.RIGHT]
                                      *np.sign(right-left))
        np.testing.assert_allclose(pair[at], sign*pair, atol=1e-14)
    with pytest.raises(ValueError):
        f.signed_images(0, 3)


def test_two_loaded_lines_and_both_receiving_ports():
    group = f.frame.group()
    states = sqrt(15)*f.frame.projector()
    for i, x in enumerate(group.bearings):
        for j, y in enumerate(group.bearings):
            dot = x@y
            h = (1+dot)/2
            same = (1+dot/3)/30
            accept, reject = (1-h)/58, (1+h-2*same)/58
            lost = 1-(1-same)/29
            u, v = states[:, i], states[:, j]
            np.testing.assert_allclose(f.count(u, v), [accept, reject, lost], atol=1e-14)
            np.testing.assert_allclose(f.count(u, v, False), [reject, accept, lost], atol=1e-14)
    # The joint position meter sums to unity and excludes coincident bearings.
    joint = abs(f.ports(states[:, 4], states[:, 16])[0])**2*58
    a, b = group.bearings[f.LEFT], group.bearings[f.RIGHT]
    np.testing.assert_allclose(joint, (1-(a*b).sum(axis=1))/450, atol=1e-14)
    np.testing.assert_allclose(np.bincount(f.LEFT, joint, 30)+np.bincount(f.RIGHT, joint, 30),
                               1/15, atol=1e-14)


def test_charge_and_neutral_origin_replay():
    hub, a, b, c = f.junction()
    assert (hub, a, b, c) == (2, 1, 3, 26)
    charged, fields = (x.copy() for x in f.arms.blank())
    for slot in (hub, c):
        p, _, s = f.arms.copies()[slot]
        f.arms.book(charged, fields, p[0], s[0])
    words = f.words.blank()[0].copy()
    place = f.words.exchange(0, hub)+f.words.exchange(1, c)
    for e in place+f.words.extract((hub, c))["swaps"]:
        if e:
            i, j = e
            words[i], words[j] = words[j], words[i]
    assert f.words.read(words)[-2:] == (1, 2)
    traces = []
    for letters in f.STEPS:
        stocks, line, bits = charged.copy(), fields.copy(), words.copy()
        costs, visits = [], []
        for letter in letters:
            j = {"A": a, "B": b, "C": c}[letter]
            gate = f.arms.contacts().index(tuple(sorted((hub, j))))
            value = sum(v*v for v in line.values())
            total = 0
            for edges, steps in f.arms.schedule(gate):
                for edge in edges:
                    value += f.arms.book(stocks, line, *edge)
                total += value*steps
            costs.append(total)
            for e in f.words.exchange(hub, j):
                if e:
                    l, r = e
                    bits[l], bits[r] = bits[r], bits[l]
            live = tuple(i for i, p in enumerate(f.arms.support()) if stocks[p[0]])
            assert tuple(i for i, v in enumerate(f.words.read(bits)[:30]) if not v) == live
            visits.append(live)
        assert (stocks, line) == (charged, fields)
        assert costs == [20856242]*10
        traces.append((sorted(visits), list(f.words.read(bits))))
    assert traces[0][0] == traces[1][0]
    ref = traces[1][1]
    assert ref == list(f.words.read(words))
    ref[a], ref[b] = ref[b], ref[a]
    assert traces[0][1] == ref
    assert f.compare()["minus"] == pytest.approx(
        dict(alternating=1, symmetric=0, recorded=0.5, fixed_register=0))
    with pytest.raises(ValueError):
        f.path("C")


def test_count_controls():
    row = f.readout()
    assert row["joint_return"] == pytest.approx(1/225)
    for result in row["second"].values():
        measured = np.array(result["outcomes"])/result["trials"]
        np.testing.assert_allclose(measured, result["probabilities"], atol=.008)
        np.testing.assert_array_equal(measured.sum(axis=1), 1)
