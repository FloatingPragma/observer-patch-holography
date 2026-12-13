"""Resolved sign and phase comparisons on a causal window of the new priority guide."""

import argparse
from hashlib import sha256
import json
from math import comb, prod
from itertools import combinations
from pathlib import Path

import numpy as np

from ...runner import check
from ..transfer import alias
from . import guide

START = 1024
HOME = tuple(START + j for j in alias.HOME)
HERE = Path(__file__).resolve().parent
GUIDE_SHA = "03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3"


def setup():
    raw = (HERE / "guide.json").read_bytes()
    assert sha256(raw).hexdigest() == GUIDE_SHA
    data = json.loads(raw)
    manifest = HERE / "receipts/level202-r13952/manifest.json"
    assert (
        sha256(manifest.read_bytes()).hexdigest()
        == data["manifest_sha256"]
        == guide.PIN
    )
    assert data["route_start"] == guide.FIRST and guide.FIRST > 7904
    p, sites = data["priorities"], data["source_offsets"]
    assert guide.schedule(sites, p) == data["schedule"]
    # Rebuild the native schedule using the last count seen at each holder.
    stamps = [-1] * guide.LENGTH
    layers = []
    for j in sorted(range(len(p)), key=p.__getitem__):
        h = max(stamps[j], stamps[j + 1]) + 1
        stamps[j] = stamps[j + 1] = h
        if h == len(layers):
            layers.append([])
        layers[h].append(j)
    d, parity = guide.align(p)
    assert len(layers) == 7 and parity == START % 2 == 0
    matching = list(range(parity, guide.LENGTH - 1, 2))
    return data, d, layers, matching


def cone(plan, extra):
    """Maximum possible support after each matching, starting in the launch window."""
    lo, hi = START - extra, START + alias.WIDTH - 1
    for layer in plan:
        assert len(set(layer) | {j + 1 for j in layer}) == 2 * len(layer)
        lo -= int(lo - 1 in layer)
        hi += int(hi in layer)
    assert 0 < lo <= hi < guide.LENGTH - 1
    return [lo, hi]


def index(i, j, k):
    return i + j * (j - 1) // 2 + k * (k - 1) * (k - 2) // 6


class Window:
    """Increasing triples in a certified interval, all other holders vacant."""

    def __init__(self, lo, hi, extra):
        self.lo = lo
        n = hi - lo + 1
        self.dim = comb(n, 3)
        x, y, z = np.transpose(
            [(i, j, k) for k in range(2, n) for j in range(1, k) for i in range(j)]
        )
        np.testing.assert_array_equal(index(x, y, z), np.arange(self.dim))
        self.moves = [
            (x + lo, x + 1 < y, np.ones_like(x)),
            (y + lo, y + 1 < z, y),
            (z + lo, z < n - 1, z * (z - 1) // 2),
        ]
        self.words = list(combinations(range(alias.WIDTH + extra), 3))
        self.window = index(*(np.array(self.words).T + START - extra - lo))

    def apply(self, v, layers, inverse=False, project=False):
        # Every gate is 1 on the even combination. On the odd combination
        # it is -i (forward), +i (inverse), or zero (all-even projector).
        factor = 0.5 if project else (0.5 - 0.5j if inverse else 0.5 + 0.5j)
        for layer in layers:
            active = np.zeros(guide.LENGTH, bool)
            active[layer] = True
            for pos, free, shift in self.moves:
                i = np.flatnonzero(free & active[pos])
                j = i + shift[i]
                d = factor * (v[i] - v[j])
                v[i] -= d
                v[j] += d
        return v

    def launch(self, groups):
        v = np.zeros((self.dim, len(groups) + 1), complex)
        v[self.window, 0] = len(self.window) ** -0.5
        for j, g in enumerate(groups, 1):
            if len(self.words) == len(alias.WORDS):
                v[self.window, j] = alias.launch(g)
            else:
                amp = alias.branch.inertia.study.amplitude
                ts = [alias.mode(n, p) for n, p in g]
                if len(g) == 1:
                    raw = np.array([amp(w, ts[0]) for w in self.words])
                else:
                    raw = np.array(
                        [
                            prod(amp((x,), t) for x, t in zip(w, ts, strict=True))
                            if all(x // 8 == i for i, x in enumerate(w))
                            else 0j
                            for w in self.words
                        ]
                    )
                v[self.window, j] = raw / np.linalg.norm(raw)
        return v

    def terminal(self, v, shift=0):
        return v[index(*(np.array(HOME) + shift - self.lo))]


def flag(window, v, matching):
    even = window.apply(v[:, 1:].copy(), [matching], project=True)
    return 1 - np.sum(abs(even) ** 2, axis=0)


def aperture(d, layers, matching, extra):
    end = cone(d[::-1] + 2 * layers + d + [matching], extra)
    # Include the shorter runs, including the run omitting the analyser.
    for m in range(3):
        for suffix in (d, []):
            x, y = cone(d[::-1] + m * layers + suffix + [matching], extra)
            assert end[0] <= x <= y <= end[1]
    window = Window(*end, extra)
    groups = alias.families()
    launch = window.launch(groups.values())
    released = window.apply(launch.copy(), d[::-1], inverse=True)
    outcomes = []
    correct = []
    blind = []
    for step in range(3):
        if step:
            window.apply(released, layers)
        v = window.apply(released.copy(), d)
        assert np.max(abs(np.sum(abs(v) ** 2, axis=0) - 1)) < 1e-12
        correct.append(flag(window, v, matching))
        blind.append(flag(window, released, matching))
        outcomes.append(window.terminal(v))
        if not step:
            assert np.max(abs(v - launch)) < 1e-13
            outcomes.extend(
                [
                    window.terminal(v, 2),
                    window.terminal(window.apply(v.copy(), [matching]), 1),
                ]
            )
    samples = np.array(outcomes)
    tests = {}
    source = json.loads(Path(alias.__file__).with_suffix(".json").read_bytes())
    for j, name in enumerate(groups, 1):
        z = alias.branch.PHASES
        shots = launch[window.window, 0, None] + launch[window.window, j, None] * z
        weights = np.sum(abs(shots) ** 2, axis=0)
        prob = abs(samples[:, 0, None] + samples[:, j, None] * z) ** 2 / weights
        cross = (prob * weights) @ z.conj() / 4
        ratios = cross[1:] / cross[0]
        old = source["trials"][name]
        if not extra:
            np.testing.assert_allclose(
                prob[:4], old["probabilities"], atol=1e-13, rtol=0
            )
            assert abs(correct[0][j - 1] - old["any_odd"]) < 1e-12
        else:
            expected = [complex(*old[field]) for field in ("cell", "glide", "sweep")]
            np.testing.assert_allclose(
                ratios, expected + [expected[-1] ** 2], atol=1e-12, rtol=0
            )
        tests[name] = dict(
            weights=weights.tolist(),
            probabilities=prob.tolist(),
            reference=float(abs(cross[0])),
            ratios=[alias.branch.pair(w) for w in ratios],
            second_residual=float(abs(ratios[-1] - ratios[-2] ** 2)),
            any_odd=np.array(correct)[:, j - 1].tolist(),
            omit_alignment=np.array(blind)[:, j - 1].tolist(),
        )
    return dict(
        support=[START - extra, START + alias.WIDTH - 1],
        raw_release_cone=cone(d[::-1], extra),
        cone=end,
        triples=window.dim,
        trials=tests,
    )


def read():
    data, d, layers, matching = setup()
    sites = data["source_offsets"]
    return dict(
        guide_sha256=GUIDE_SHA,
        manifest_sha256=guide.PIN,
        route_start=guide.FIRST,
        compared_offsets=[[sites[j + i] for j in HOME] for i in (0, 1, 2)],
        counts=[0, 7, 14],
        phase_rows=[
            "initial",
            "initial shifted two",
            "initial even layer shifted one",
            "seven",
            "fourteen",
        ],
        ratios=["cell", "glide", "one sweep", "two sweeps"],
        settings=["1", "-1", "i", "-i"],
        original=aperture(d, layers, matching, 0),
        extended=aperture(d, layers, matching, 2),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    output = Path(__file__).with_suffix(".json")
    observed = read()
    if options.write:
        output.write_text(json.dumps(observed, indent=2) + "\n")
    check(observed, json.loads(output.read_bytes()))
    print(output.name, "verified")
