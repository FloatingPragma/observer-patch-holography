"""Cross the three phase readers with full labelled, signed exchanges."""

from itertools import permutations, product
import json
from math import sqrt

import numpy as np
import pytest

from . import weak_revisit as r

inv, c = r.inv, r.c
LABELS = (0, 1, 2, 3, 5, 6)
LOC = 7**np.arange(12, dtype=np.int64)


def test_energy_from_counts_only():
    data = json.loads(r.OUT.read_bytes())
    assert r.run() == data
    assert data["source"] == json.loads(r.inv.rail.OUT.read_bytes())["source"]
    cost = 4.46974667552-5+sqrt(5)
    for name, gain in (("common", 1), ("half", .5)):
        arms = data[name]
        lo, hi = r.decode(arms)[-1]["gap"]
        assert lo < gain*cost < hi and hi-lo < .001
        with pytest.raises(ValueError, match="branch"):
            r.decode(arms[1:])
        for bank in arms:
            for flag in ("pair", "remove", "insert"):
                assert all(sum(row) == r.N and min(row) >= 0 for row in bank[flag])
    with pytest.raises(ValueError, match="Unresolved"):
        r.decode(data["copied"])
    # The clean and changed instruments must not silently calibrate one another.
    with pytest.raises(ValueError, match="branch"):
        r.decode([data["common"][0], data["half"][1]])


def test_incomplete_or_impossible_counts_cannot_give_a_phase():
    arms = json.loads(r.OUT.read_bytes())["common"]
    with pytest.raises(ValueError, match="No clock"):
        r.decode([])
    for bad in (-1, r.N+1, 0.75*r.N, True):
        with pytest.raises(ValueError, match="Invalid dimer"):
            r.decode([dict(arms[0], clock=bad)])
    for end in (r.N//2, r.N):
        with pytest.raises(ValueError, match="Unresolved dimer"):
            r.decode([dict(arms[0], clock=end)])
    for key in ("remove", "insert", "pair"):
        x, y = arms[0][key]
        for rows in ([x], [y], [x, y, x]):
            with pytest.raises(ValueError, match="Both X and Y"):
                r.decode([dict(arms[0], **{key: rows})])
    # Keep the sum fixed while corrupting the two sign counts.
    x, y = arms[0]["pair"]
    missed, refused, minus, plus = x
    with pytest.raises(ValueError, match="integers"):
        r.read_angle([[missed, refused, minus+.5, plus-.5], y])
    with pytest.raises(ValueError, match="Incomplete"):
        r.read_angle([[missed, refused, minus-1, plus], y])


def labelled():
    _, packet, blank, _ = r.states()
    words = np.array(list(permutations(range(12), 5)))
    rgb, l, d = words[:, :3], words[:, 3], words[:, 4]
    rank = {tuple(t): i for i, t in enumerate(c.TRIPLES)}
    where = np.array([rank[tuple(t)] for t in np.sort(rgb, axis=1)])
    sign = np.sign((rgb[:, 1]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 0])*(rgb[:, 2]-rgb[:, 1]))
    index = inv.INDEX[np.column_stack((np.sort(rgb, axis=1), l, d)) @ inv.KEY]
    full = packet[index]*sign/sqrt(6)
    labels = np.zeros((len(words), 12), dtype=int)
    labels[np.arange(len(words))[:, None], words] = LABELS[1:]
    keys, first = np.unique((labels*(labels != 5)) @ LOC, return_index=True)
    ref = blank[where[first]]*sign[first]/sqrt(54)
    assert abs(ref @ ref-1) < 1e-13 and abs(full @ full-1) < 1e-13
    return labels, full, keys, ref


def partial(data, turn):
    """Sum actual histories at A for any two exchanges and one internal permutation."""
    labels, packet, keys, ref = data
    first = labels[:, r.hop.A]
    final = labels[:, np.argsort(turn)]
    loc = turn[r.hop.A]
    encoded = final @ LOC
    out = {}
    eye = np.eye(7, dtype=int)
    needed = eye[5]-eye[0]
    for a, b, d, e in product(LABELS, repeat=4):
        if not np.array_equal(eye[a]-eye[b]+eye[d]-eye[e], needed):
            continue
        valid = (first == a) & ((b if loc == r.hop.A else final[:, r.hop.A]) == d)
        y = encoded[valid]+(b-a)*LOC[loc]+(e-d)*LOC[r.hop.A]
        idx = np.searchsorted(keys, y)
        assert np.array_equal(keys[idx], y)
        out[a, b, d, e] = packet[valid] @ ref[idx]
    return out


def test_product_identity_and_intermediate_fields():
    data = labelled()
    _, _, _, chart = r.states()
    assert chart[r.hop.A] == r.hop.B
    rng = np.random.default_rng(945)
    v, a = r.calibration()
    i = np.arange(12)
    j, dark = i.copy(), i.copy()
    j[8], j[3] = 3, 8
    dark[8], dark[4] = 4, 8
    for p, q in [(i, i), (j, i), (i, j), (dark, dark), (j, j)]+[
            (rng.permutation(12), rng.permutation(12)) for _ in range(5)]:
        # Project A forward and the far chamber backward. Include every label
        # on both bookings, even a nonzero stock for which the write vanishes.
        near = partial(data, p)
        far = partial(data, np.argsort(q))
        sectors = {}
        for (x, y, d, e), f in near.items():
            first = r.hop.swap_term(x, y)
            last = r.hop.swap_term(d, e, first.flux)
            assert first.amplitude == last.amplitude == 1
            assert last.flux == 3
            sectors[first.flux] = sectors.get(first.flux, 0.)+f*far[d, e, x, y]
        left = a @ (c.matrix(c.action(p)).T @ v)
        right = v @ (c.matrix(c.action(q)).T @ a)
        for key in sectors:
            expected = left*right/3 if key in (0, 3) else 0
            assert abs(sectors[key]-expected) < 2e-14
        assert abs(sum(sectors.values())-2*left*right/3) < 2e-14
        if p is j and q is j:
            assert abs(sum(sectors.values())) > .002
        if p is dark:
            assert abs(sum(sectors.values())) < 1e-15
