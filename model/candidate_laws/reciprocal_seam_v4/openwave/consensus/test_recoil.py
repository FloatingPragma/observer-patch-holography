"""Reconstruct the response independently on the path and small registered trees."""

from itertools import permutations
import json
from pathlib import Path

import mpmath as mp
import numpy as np

from ...dynamics import Sector, _layers
from ...runner import check
from ..local_energy import binding
from . import recoil


def test_saved_and_interval():
    saved = json.loads(Path(recoil.__file__).with_suffix(".json").read_bytes())
    check(recoil.read(), saved)
    a, b, c = saved["readings"][1:]
    assert [p["mode"] for p in [a, b, c]] == [76, 114, 152]
    iv = mp.iv

    def scale(r):
        return iv.pi * r["mode"] / 457

    def phase(r):
        return r["phase"] + iv.mpf([-1e-6, 1e-6])

    k, k2, r = [scale(i) for i in (a, b, c)]
    e, f, h = [phase(i) for i in (a, b, c)]
    # Eliminate the speed before predicting the third phase.
    mass = (k * k * f * f - k2 * k2 * e * e) / (2 * (k2 * k2 * e - k * k * f))
    estimate = iv.sqrt(mass**2 + (r / k) ** 2 * e * (2 * mass + e)) - mass
    assert saved["phase_bound"] < 1e-6 and estimate - h > 0.0015
    assert mass > 1.45 and mass < 1.46


def test_direct_gate():
    path = binding.apparatus(False)
    # Every strict ordering up to five holders, plus two longer actual pieces.
    for length in (2, 3, 4, 5, 9, 16):
        sites = path["sites"][:length]
        orderings = (
            permutations(range(length - 1))
            if length < 6
            else [path["priority"][: length - 1]]
        )
        for priority in orderings:
            order = sorted(range(length - 1), key=priority.__getitem__)
            edges = [(sites[i], sites[i + 1]) for i in order]
            sec = Sector(
                edges, {s: 4 * (s == sites[0]) for s in sites}, [0] * len(edges)
            )
            idx = [sites.index(sec.owners[w.index(4)]) for w in sec.words]
            _, e, v = recoil.modes(priority)
            for j, phase in enumerate(e):
                after = sec.evolve(len(sec.layers), v[idx, j])
                np.testing.assert_allclose(
                    after, np.exp(-1j * phase) * v[idx, j], atol=2e-13, rtol=0
                )


def test_no_reference_for_rest():
    priority = [2, 0, 3, 1]
    layers = [[0, 2], [1, 3]]
    assert len(_layers([(i, i + 1) for i in np.argsort(priority)])) == 2
    layers = layers[::-1]
    _, _, v = recoil.modes(priority)
    phase, readings = recoil.measure(v, layers)
    u = 1 / np.sqrt(len(v))
    # Every word here has one upper. An arbitrary shift per upper at every
    # count leaves all four terminal frequencies unchanged.
    for z, p in zip((1, -1, 1j, -1j), readings, strict=True):
        x = recoil.evolve((u + z * v) / np.sqrt(2), layers)
        for cost in (-2, 0.17, 3):
            np.testing.assert_allclose(
                abs(x * np.exp(-2j * cost)) ** 2, p, atol=1e-14, rtol=0
            )
    assert max(phase) > 2
