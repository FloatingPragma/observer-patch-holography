"""Check native priority results by direct propagation in an aligned window."""

from collections import defaultdict
from itertools import combinations
import json

import numpy as np

from . import guide_alias as g


def test_native():
    result = g.read()
    g.check(result, json.loads(g.HERE.joinpath("guide_alias.json").read_bytes()))
    for kind in ["original", "extended"]:
        trial = result[kind]
        assert trial["cone"] == [996, 1069] and trial["triples"] == 64824
        for name, record in trial["trials"].items():
            if name == "compact":
                assert max(record["any_odd"]) < 0.171
            else:
                assert min(record["any_odd"]) > 0.965
            if kind == "original":
                assert record["second_residual"] > 0.32
            else:
                assert record["second_residual"] < 1e-12
            assert record["reference"] > 0.00042
            assert abs(record["any_odd"][1] - record["omit_alignment"][1]) > 0.006


def test_support():
    _, d, layers, matching = g.setup()
    for extra in (0, 2):
        for step in (0, 1, 2):
            for suffix in (d, []):
                plan = d[::-1] + layers * step + suffix + [matching]
                touched = set(range(g.START - extra, g.START + 22))
                for layer in plan:
                    touched.update(
                        {
                            x
                            for j in layer
                            if j in touched or j + 1 in touched
                            for x in (j, j + 1)
                        }
                    )
                assert touched == set(range(min(touched), max(touched) + 1))
                assert [min(touched), max(touched)] == g.cone(plan, extra)
    # A joint upper reply at each even site has eight aligned input sites after two sweeps.
    for i, h in enumerate(g.HOME):
        touched = {h}
        for p in [1, 0, 1, 0]:
            touched |= {j + 1 if j % 2 == p else j - 1 for j in touched}
        assert touched == set(range(g.START - 2 + 8 * i, g.START + 6 + 8 * i))


def test_independent_sign_and_phase():
    # In a given matching the all-even subspace has one constant vector per
    # pattern of pair loads. Sum amplitudes in each orthogonal block.
    data = json.loads(g.HERE.joinpath("guide_alias.json").read_bytes())
    for extra, key in [(0, "original"), (2, "extended")]:
        left, right = data[key]["support"]
        width = right - left + 1 + 8
        words = list(combinations(range(width), 3))
        lookup = {w: i for i, w in enumerate(words)}
        home = lookup[tuple(x - left + 4 for x in g.HOME)]
        orbits = defaultdict(list)
        for i, w in enumerate(words):
            orbits[tuple(x // 2 for x in w)].append(i)
        window = g.Window(left, right, extra)
        initial = window.launch(g.alias.families().values())
        v = np.zeros((len(words), 4), complex)
        for w, r in zip(window.words, window.window, strict=True):
            v[lookup[tuple(x + 4 for x in w)]] = initial[r]
        for step in range(3):
            if step:
                g.alias.branch.inertia.sweep(v, words, width)
            even = sum(
                abs(v[lut, 1:].sum(axis=0)) ** 2 / len(lut) for lut in orbits.values()
            )
            for j, record in enumerate(data[key]["trials"].values(), 1):
                assert abs(1 - even[j - 1] - record["any_odd"][step]) < 1e-12
                p = (
                    abs(v[home, 0] + g.alias.branch.PHASES * v[home, j]) ** 2
                    / record["weights"]
                )
                np.testing.assert_allclose(
                    p, record["probabilities"][(0, 3, 4)[step]], atol=1e-13, rtol=0
                )
