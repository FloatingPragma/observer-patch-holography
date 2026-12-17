"""Independent seat counts, sharp C bound and replay at fixed stops."""

import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np

from . import triple_check as t

DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_every_seat_pattern_and_endpoint():
    patterns = list(combinations(range(10), 6))
    words = np.array([[int(i in p) for i in range(10)] for p in patterns])
    hits = t.events(words)
    assert hits.sum(1).tolist() == [165, 70, 79, 129, 204, 23]
    for p, row in zip(patterns, hits.T, strict=True):
        runs = [set(range(i, i + 3)) for i in range(8)]
        blocks = [set(range(i, i + 4)) for i in range(7)]
        assert list(row[:4]) == [
            any(r.issubset(p) for r in runs),
            set(p[:3]) in runs,
            all(any(set(q) <= r for r in blocks) for q in (p[:3], p[3:])),
            all(any(set(p[i : i + 2]) <= r for r in runs) for i in (0, 2, 4)),
        ]
        if not row[4]:
            assert 0 in p and 9 in p and (1 not in p or 8 not in p)
    # sinc decreases here. Use the alternating lower polynomial at the
    # largest possible argument and a lower bound for the prefactor.
    z = F(31416, 40000) ** 2 + F(8, 216) ** 2
    assert z < 1
    low = (F(314159, 400000) * (1 - z / 6 + z**2 / 120 - z**3 / 5040)) ** 2
    assert 1 - low < (1 - 2 * F(14636, 100000)) ** 2


def test_compressed_operator_and_attaining_input():
    g = t.o.c.profile.source.guide(False)
    miss = np.repeat(~t.events(g.data[0])[4], 5)
    assert miss.sum() == 6 * 6 * 5
    gate = g.layer(t.o.schedule()[2])
    h = t.o.transfer(8)
    factor = np.linalg.norm(gate[miss][:, miss].toarray(), 2)
    assert abs(factor**2 - (1 - h)) < 1e-12
    (index,) = np.flatnonzero((g.data[0] == DATA["separate_C"]["layout"]).all(1))
    v = np.zeros(len(miss), complex)
    v.reshape(-1, 5)[index] = g.det
    x = v + gate.conj().T @ (miss * (gate @ v)) / factor
    x /= np.linalg.norm(x)
    for y in (x, gate @ x):
        assert abs(np.linalg.norm(y[~miss]) ** 2 - (1 - factor) / 2) < 1e-12


def test_spares_and_ordinary_colours():
    patterns = list(combinations(range(10), 6))
    words = np.array([[int(i in p) for i in range(10)] for p in patterns])
    valid = t.divisions(words)
    assert np.bincount(valid.sum(0)).tolist() == [129, 60, 16, 4, 1]
    for p, flags in zip(patterns, valid.T, strict=True):
        for spare, hit in zip((0, 3, 6, 9), flags, strict=True):
            starts = [i + (i >= spare) for i in (0, 3, 6)]
            groups = [tuple(j for j in p if i <= j < i + 3) for i in starts]
            assert hit == all(len(group) == 2 for group in groups)
            if hit:
                assert spare not in p
                assert groups == [p[:2], p[2:4], p[4:]]
    colours = t.o.c.WORDS
    paired = (colours[:, ::2] == colours[:, 1::2]).all(1)
    assert paired.sum() == 6
    assert all(len(set(v[::2])) == 3 for v in colours[paired])
    _, guarded = t.o.c.certificate()
    np.testing.assert_array_equal(paired, guarded)


def test_joint_colour_and_layout_control():
    groups = DATA["candidate_groups"]
    h, tags = np.asarray(groups["stops"]["8"]) / t.o.UNIT
    assert h[1] > h[0] and tags[0] > 0.153 and tags[1] == 0
    h, tags = np.asarray(groups["uniform_1_128"]) / t.o.UNIT
    assert np.all(3 * tags <= h)
    assert np.all((6 * tags - h)[::2] > [0.2719, 0.2210])
    assert np.all((6 * tags - h)[1::2] < 0)


def test_registered_stops_and_two_simple_hops():
    replay = json.loads(json.dumps(t.report()))
    groups = DATA["candidate_groups"]
    for calc, ref in ((replay.pop("candidate_groups"), groups), (replay, DATA)):
        for key in ("stops", "uniform_1_128"):
            a, b = calc.pop(key), ref[key]
            if key == "stops":
                assert list(a) == list(b)
                a, b = list(a.values()), list(b.values())
            np.testing.assert_allclose(a, b, rtol=0, atol=3)
        assert calc == {
            k: v
            for k, v in ref.items()
            if k not in ("stops", "uniform_1_128", "candidate_groups")
        }
    control = DATA["separate_C"]
    assert control["before"] == control["wait_8"] == [0] * 6
    assert abs(control["full"][4] / t.o.UNIT - t.o.transfer(8)) < 1e-9
    for j in (1, 3):
        p = DATA["stops"]["1"][1][j] / t.o.UNIT
        assert abs(p - (1 - t.o.transfer(8))) < 1e-9
        after = groups["stops"]["2"]
        expected = t.o.transfer(8) * t.o.transfer(8 if j == 1 else 1)
        assert abs(after[0][j] / t.o.UNIT - expected) < 1e-9
        assert after[1][j] == 0
    assert groups["split_wait_5_at_2"] == [[0, 0], [0, 0]]
    late = np.array(DATA["stops"]["128"]) / t.o.UNIT
    assert late[5, 1::2].min() > 0.126 and late[5, ::2].max() < 0.046
