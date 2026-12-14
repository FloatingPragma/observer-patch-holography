"""Compare full recorded paths on native visits to the all-length formula."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
import json

import numpy as np

from . import diary as m
from .test_contact_clock import native


def test_interval_and_strict_gap():
    report = m.read()
    assert report == json.loads(m.OUT.read_bytes())
    x = report["control_minus_blank_nats"]
    assert x["with_final_census"][1] < -97000000
    assert all(hi < -7500000 for lo, hi in x["visits"].values())
    assert x["from_four_on"][1] < -57000000
    assert F(report["blank_minus_reference_rate_in_bits"]) == F(-17, 3600)


def test_projector_preparation_and_spectator_pairs():
    # Build the actual mixtures, including off-diagonal terms.
    grid = np.arange(243).reshape((3,) * 5)
    eye = np.eye(243)

    def project(sites, sign):
        result = np.zeros_like(eye)
        for p in permutations(sites):
            parity = sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
            axes = list(range(5))
            for a, b in zip(sites, p, strict=True):
                axes[a] = b
            result += sign**parity * eye[grid.transpose(axes).ravel()]
        return result / m.factorial(len(sites))

    sym = project(range(5), 1)
    assert np.isclose(sym.trace(), 21)
    trial = 4 / 9 * sym / 21
    for triple in combinations(range(5), 3):
        complement = tuple(sorted(set(range(5)) - set(triple)))
        op = project(triple, -1) @ project(complement, -1)
        assert np.isclose(op.trace(), 3)
        trial += 5 / 9 * op / 30
    assert (
        abs(trial.diagonal() - np.array([float(m.control(w)) for w in m.WORDS])).max()
        < 1e-15
    )
    for gate in native():
        assert abs(gate @ trial @ gate.conj().T - trial).max() < 1e-14
    for i, j in combinations(range(5), 2):
        order = np.moveaxis(grid, (i, j), (0, 1)).reshape(9, 27)
        pair = np.einsum(
            "ijkj->ik", trial[order[:, :, None, None], order[None, None, :, :]]
        )
        assert abs(pair - np.eye(9) / 9).max() < 1e-14


def instrument(gate, step):
    # Each record maps distinct initial words to distinct surviving final
    # words. This checks interference is absent even for coherent launches.
    rows = []
    seen = set()
    for j, w in enumerate(m.WORDS):
        actions = []
        x, y = w[1], w[3]
        for k in np.flatnonzero(abs(gate[:, j]) > 1e-12):
            u = m.WORDS[k]
            one = 2 * (u[2 * step] != x) + (u[1] != x)
            two = 2 * (u[2 + 2 * step] != y) + (u[3] != y)
            assert max(one, two) < 3
            answer = (x, one, y, two, u[4 * (1 - step)])
            assert (answer, k) not in seen
            seen.add((answer, k))
            actions.append((answer, k, abs(gate[k, j]) ** 2))
        assert abs(sum(t for _, _, t in actions) - 1) < 1e-13
        rows.append(actions)
    return rows


def test_read_every_path_through_four_native_visits():
    instruments = [instrument(g, j) for j, g in enumerate(native())]
    ref = m.reference()
    receipt = m.certificate()
    paths = [
        ((), j, float(ref[w]), float(m.control(w) - F(1, 243)))
        for j, w in enumerate(m.WORDS)
    ]
    for n in range(1, 5):
        paths = [
            (history + (reply,), k, p * chance, d * chance)
            for history, j, p, d in paths
            for reply, k, chance in instruments[(n - 1) % 2][j]
        ]
        bins = defaultdict(lambda: [0.0, 0.0])
        for history, _, p, d in paths:
            bins[history][0] += p
            bins[history][1] += d
        p, d = np.array(list(bins.values())).T
        assert abs(p.sum() - 1) < 1e-13 and abs(d.sum()) < 1e-13
        if n == 1:
            assert len(p) == 243 and abs(p - 1 / 243).max() < 1e-15
        else:
            low, high = receipt["visits"][str(n)]
            assert low < -m.UNIT * (d @ np.log(p)) < high
        full = -sum(d * np.log(p) for _, _, p, d in paths)
        low, high = receipt["with_final_census"]
        assert low < m.UNIT * full < high
