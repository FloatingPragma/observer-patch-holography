"""Rebuild all six visits and the one local copy using interval pair blocks."""

import json
from collections import defaultdict
from itertools import product

import numpy as np
from flint import acb, arb, ctx

from . import field_bend as bend


def test_addresses_clocks_and_refusal():
    data = json.loads(bend.OUTPUT.read_bytes())
    actual = bend.report()
    for arm in (None, "sameColourControl"):
        x, y = (data[arm], actual[arm]) if arm else (data, actual)
        for label in ("free", "copied"):
            np.testing.assert_allclose(x.pop(label), y.pop(label), rtol=0, atol=2e-13)
    assert data == actual
    assert data["archivedLoads"] == [2, 1, 2, 1]
    assert data["admission"] == [205, 262144]
    assert data["visitsPerList"] == [1, 2, 2, 1]
    assert data["contactOrder"] == [[0, 1], [1, 2], [2, 3]]
    raw = bend.path.registration()
    world = bend.path.a.ldc(raw)
    for view, expected in enumerate(world["views"]):
        axis, j = 1 + (view // 7) % 2, view % 7
        coords = []
        for point, k, t in zip(
            data["point"], data["homes"], data["counts"], strict=True
        ):
            idx = [0, 1, 4 if view >= 14 else 2, 3]
            v = (np.array(point) - world["anchors"][j])[idx]
            assert max(abs(v)) == t[j]
            r = v[1:] - v[0] * np.array([1, axis, 1])
            assert tuple(r) == tuple(expected[k])
            coords.append(r)
        a, b, c = np.diff(coords, axis=0)
        assert abs(np.cross(a, b) @ c) == 4 * (axis + 1)


def _turn(state, i, copy):
    """Propagate a word and its electric links without constructing a sector."""
    next_state = defaultdict(acb)
    q = bend.path.dynamics.Q
    g = arb.pi() / 4
    for (word, links, bit), amp in state.items():
        moved = list(word)
        moved[i], moved[i + 1] = moved[i + 1], moved[i]
        changed = list(links)
        changed[i] += q[moved[i]] - q[word[i]]
        a = arb(sum(x * x for x in links)) / 108
        b = arb(sum(x * x for x in changed)) / 108
        d = (a - b) / 2
        w = (g * g + d * d).sqrt()
        phase = acb(0, -g - (a + b) / 2).exp()
        stay = phase * acb(w.cos(), -d * w.sin() / w)
        hop = phase * acb(0, g * w.sin() / w)
        for labels, flux, factor in (
            (word, links, stay),
            (tuple(moved), tuple(changed), hop),
        ):
            key = labels, flux, (labels[0] == 5 if copy else bit)
            next_state[key] += amp * factor
    return next_state


def test_all_sharp_positive_colours_and_single_copy():
    data = json.loads(bend.OUTPUT.read_bytes())
    with ctx.workprec(128):
        for x, y in product((1, 2, 3), repeat=2):
            expected = data if x != y else data["sameColourControl"]
            for mode in ("free", "copied"):
                state = {((x, 5, 4, y), (0, 0, 0), None): acb(1)}
                for k in range(7):
                    if k:
                        state = _turn(state, (k - 1) % 3, k == 1 and mode == "copied")
                    if k % 3:
                        continue
                    hits = [arb(0) for _ in range(4)]
                    for (word, _, _), amp in state.items():
                        hits[word.index(5)] += abs(amp) ** 2
                    assert abs(sum(hits) - 1) < arb("1e-30")
                    assert all(
                        abs(p - arb(str(r))) < arb("6e-14")
                        for p, r in zip(hits, expected[mode][k // 3], strict=True)
                    )
    control = data["sameColourControl"]
    assert control["free"][:2] == data["free"][:2]
    assert control["free"][2][1] - data["free"][2][1] > 0.015
    assert control["copied"][2][0] == data["copied"][2][0]
