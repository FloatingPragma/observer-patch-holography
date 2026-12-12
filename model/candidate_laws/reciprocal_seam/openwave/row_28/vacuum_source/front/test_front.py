"""Exact controls, with area in units of 4π in the smooth examples."""

from copy import copy
from fractions import Fraction as Q
import json

import pytest

from . import read


def interpolate(areas, s, t):
    if not s*t*(s-t):
        raise ValueError("Three distinct advances required")
    a, b, c = areas
    D = (Q(c-a, t) - Q(b-a, s))/(t-s)
    return Q(b-a, s) - s*D, D


def curvature(areas, s, t, expansion=0, euler=2, correction=0):
    L, D = interpolate(areas, s, t)
    return (Q(euler, 2)+expansion*L+correction-D)/areas[0]


def test_affine_sign_orientation_and_changes():
    # Expanding spatially flat de Sitter. Inward light at radius 2.
    assert curvature([4, 4, 4], 1, 7, Q(1, 2)) == Q(1, 4)
    # The outward normal gives B=I. Reversing the affine sign changes L.
    assert curvature([4, 16, 256], 1, 7, Q(1, 2)) == Q(1, 4)
    assert curvature([4, 16, 256], -1, -7, Q(-1, 2)) == Q(1, 4)
    # Flat space, a round outward front of initial radius 2.
    assert curvature([4, 9, 25], 1, 3) == 0
    assert curvature([4, 9, 25], 1, 4) != 0
    # A polynomial alone could equal its launch value twice.
    assert [1-s+s*s for s in (0, 1, 1)] == [1, 1, 1]
    for pair in [(0, 1), (1, 0), (1, 1)]:
        with pytest.raises(ValueError):
            interpolate([1, 1, 1], *pair)


def test_topology_and_weyl_controls():
    # Flat torus and Nariai are different equal-area controls.
    assert curvature([1]*3, 1, 3, euler=0) == 0
    assert curvature([1]*3, 1, 3, correction=Q(-2, 3)) == Q(1, 3)
    assert curvature([1]*3, 1, 3) == 1


def test_one_launch_and_three_peaking_sections():
    actual = read.record()
    assert actual == json.loads((read.HERE/"record.json").read_text())
    samples = actual["samples"]
    assert {s["inferred_total"] for s in samples} == {"160"}
    assert len({s["marked_digest"] for s in samples}) == 4
    assert [len(s["faces"]) for s in samples] == [15, 18, 27, 14]
    a, b, c, d = [Q(s["first_arrival_weight"]) for s in samples]
    assert a < b < c > d
    for s, t in ((1, 2), (1, 100), (3, 4), (5, 7)):
        for h in (0, 1, 9):
            assert curvature([a, c, d], s, t, h)*160 > Q(320, 43)
    assert d - 3*c + 3*b - a == Q(-32, 3)


def test_fixed_or_altered_background():
    # With no marker no rim has a first signed signal.
    c, _, _ = read.chart()
    bare = read.loop.readbacks(c.curl, c.areas, {}, range(c.faces), 4)
    assert not any(any(row) for row in bare)
    epochs = read.loop.readbacks(c.curl, c.areas, {3:1}, range(c.faces), 4)
    reverse = read.loop.readbacks(c.curl, c.areas, {3:-1}, range(c.faces), 4)
    assert reverse == [[-v for v in row] for row in epochs]
    # A simultaneous second circulation is a nonzero common background.
    back = read.loop.readbacks(c.curl, c.areas, {70:1}, range(c.faces), 4)
    both = read.loop.readbacks(c.curl, c.areas, {3:1, 70:1}, range(c.faces), 4)
    assert both != epochs
    assert [[u-v for u, v in zip(x,y,strict=True)]
            for x,y in zip(both,back,strict=True)] == epochs
    # Change a distant area, keeping incidence and all those early readings.
    changed = copy(c)
    weights = list(c.areas)
    assert weights[70] == 1
    weights[70] = Q(2)
    changed.areas = tuple(weights)
    assert read.loop.readbacks(c.curl, changed.areas, {3:1}, range(c.faces), 4) == epochs
    panels, _ = read.response(changed)
    assert {p["inferred_total"] for p in panels} == {"161"}
    assert [p["first_arrival_weight"] for p in panels] == ["43/2", "233/6", "265/6", "161/6"]
