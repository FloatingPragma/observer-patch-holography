"""Independent full nine-colour trace, detector and moving controls."""

import json
from collections import Counter
from functools import cache
from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...charts import booked_generators
from . import ruler_source
from . import spoke_motion as move
from . import spoke_range as arm
from .registration import HERE, digest
from .test_motion import same

ALL = "ABCDEFGHI"
KEYS = "GDHI"
EPS = 0.00002
FULL = tuple(range(9))


def read(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def first(i, j):
    """Follow all layers from the first available injection. Infer the
    earliest influence by following both ends of every touched contact."""
    order = read("end_map")["layers"]
    start = j if i == "G" else i
    for n, layer in enumerate(order):
        if any(set(e) == {"G", start} for e in layer):
            break
    live = {i}
    trail = []
    for run in order[n:] + order[:n]:
        trail.extend(run)
        for e in run:
            if live.intersection(e):
                live.update(e)
        if j in live:
            return tuple(trail)
    raise AssertionError((i, j))


def cycle(a, b, x, y):
    """Trace two insertions times the permutation a b^-1. A lone
    traceless matrix on a cycle kills the term. Otherwise the remaining
    cycles each contribute three and the eight spectator inputs cost 3^8."""
    perm = dict(zip(b, a, strict=True))
    count = 0
    for k in FULL:
        if k not in perm:
            continue
        members = set()
        while k in perm:
            members.add(k)
            k = perm.pop(k)
        if (a[x] in members) != (y in members):
            return 0
        count += 1
    return 3 ** (count - 1)


@cache
def trace_gain(i, j):
    """Sum all forward and reverse exchange histories with integer weights.
    Everywhere occupied, every configuration has the same electric phase."""
    if i == j:
        return 1.0
    ops = first(i, j)
    words = {FULL: 1}
    for edge in ops:
        a, b = map(ALL.index, edge)
        swap = list(FULL)
        swap[a], swap[b] = b, a
        after = Counter()
        for key, k in words.items():
            after[key] += k * (1 - 1j)
            after[tuple(swap[s] for s in key)] += k * (1 + 1j)
        words = after
    x, y = ALL.index(i), ALL.index(j)
    numerator = sum(
        u * v.conjugate() * cycle(a, b, x, y)
        for a, u in words.items()
        for b, v in words.items()
    )
    assert numerator.imag == 0
    return numerator.real / (4 ** len(ops) * 3**8)


def port_axes():
    p = booked_generators()[:, :3, :3]
    return {
        "G": np.zeros((3, 3)),
        **{k: p[j] - p[j].conj() for k, j in zip("DHI", [8, 0, 2], strict=True)},
    }


def visibility(a, b):
    def f(t):
        u = expm(-1j * t * b) @ expm(1j * t * a)
        assert abs(u.imag).max() < 1e-12
        return np.trace(u).real / 3

    return (4 * f(pi / 2) - f(pi)) / 5, f(pi)


def test_nine_holder_paths():
    source = ruler_source.read()
    raw = read("spoke_signals")
    assert raw["registration_sha256"] == digest(ruler_source.FILE)
    assert source["manifest_sha256"] == raw["manifest_sha256"]
    assert raw["attempts_per_question"] == 2**38
    assert raw["stations"] == {k: source["names"][ALL.index(k)] for k in KEYS}
    for name, port in zip("DHI", [8, 0, 2], strict=True):
        rows = source["facts"][ALL.index(name)][4]
        assert [x[0] for x in rows if x[1] == raw["stations"]["G"]] == [port]
    axes = port_axes()
    channels = set()
    for (i, j), hits in raw["reference_and_mixed"].items():
        gain = trace_gain(i, j)
        channels.add(gain)
        v, _ = visibility(axes[i], axes[j])
        assert np.max(abs(arm.means(hits) - gain * np.array([1, v]))) < EPS
    assert channels == {0.125, 0.25, 0.5} and trace_gain("D", "H") == 2 * trace_gain(
        "H", "D"
    )
    for (i, j), hits in raw["tip_reversed_and_half_turn"].items():
        u, v = visibility(axes[i], axes[j])
        s, t = visibility(-axes[i] if i == "D" else axes[i], axes[j])
        assert (
            np.max(abs(arm.means(hits) - trace_gain(i, j) * np.array([u, s, v, t])))
            < EPS
        )
        assert abs(v - t) < 1e-12


def test_colour_lottery():
    rng = np.random.default_rng(1515)
    p = booked_generators()[:, :3, :3]
    for _ in range(9):
        a, b = (
            sum(
                amp * x
                for amp, x in zip(rng.normal(size=12), p - p.conj(), strict=True)
            )
            for _ in range(2)
        )
        a /= np.linalg.norm(a) / sqrt(2)
        b /= np.linalg.norm(b) / sqrt(2)
        mixed, _ = visibility(a, b)
        assert abs(2.25 - 3.75 * mixed - np.linalg.norm(a - b) ** 2 / 2) < 1e-11
        for angle in [0.33, pi / 2, pi]:
            u = expm(-1j * angle * b) @ expm(1j * angle * a)
            trial = np.mean([np.trace((t - t.conj()) @ u @ t @ u.conj().T) for t in p])
            assert abs(trial - np.trace(u) / 3) < 1e-12


def test_box_and_missing_links():
    assert arm.freeze() == read("spoke_forecast")
    assert arm.freeze()["simultaneous_risk"] < 2e-22
    for d in arm.measurements().values():
        assert np.max(abs(d[0, 1:] - 1)) + arm.RANGE_ERROR < 0.002
        outer = d[1:, 1:][np.triu_indices(3, 1)]
        assert min(outer) - arm.RANGE_ERROR > 2.893
        assert max(outer) + arm.RANGE_ERROR < 2.896
        for i, j in combinations(range(4), 2):
            x = arm.fold(d, i, j)
            assert np.linalg.matrix_rank(x - x[0]) == 2
            for s, t in combinations(range(4), 2):
                err = abs(d[s, t] - np.dot(x[s] - x[t], x[s] - x[t]))
                assert err > 0.30 if (s, t) == (i, j) else err < 1e-10
        # A single plane-compatible edit to the placement lies far
        # outside the allowed interval on the dropped pair.
        assert np.min(np.linalg.eigvalsh(arm.gram(d))) > 0.105


def test_hidden_motion_and_clock():
    sample = read("spoke_motion")
    assert sample["forecast_sha256"] == digest(arm.PREDICTION)
    # Three successive updates at G, starting with half at G and I.
    law = np.array([[8, 0, 0, 8], [4, 4, 0, 8], [2, 4, 2, 8], [5, 4, 2, 5]]) / 16
    true = np.full((4, 4), 2 + 2 / sqrt(5))
    true[0, :] = true[:, 0] = 1
    np.fill_diagonal(true, 0)
    assert np.linalg.eigvalsh(arm.gram(true))[0] > 0.1
    out = move.run()
    same(out, read("spoke_motion_report"))
    assert max(out["largest_disagreements"].values()) < 0.000112
    for name, d in arm.measurements().items():
        obs = 2.25 - 30 * arm.means(sample["copies"][name])
        assert np.max(abs(obs - law @ true)) < arm.MOVING_ERROR
        p, _ = move.infer(d, obs[:, 1:])
        assert np.max(abs(p - law)) < 0.0001
        assert np.linalg.svd(np.diff(p[:, 1:], axis=0), compute_uv=False)[-1] > 0.124
        assert np.max(abs(p @ d[:, 0] - obs[:, 0])) < 0.000116
        # A permuted location in the blank control must be detectable.
        assert np.max(abs(p @ d[:, 0] - obs[::-1, 0])) > 0.18
        trial = out["reconstructions"][name]
        vel = np.array(trial["velocities"])
        assert abs(np.linalg.det(vel)) > 0.001
        assert trial["pulse_forecast_max_error"] < 0.000195
        assert trial["comparisons"]["min_stationary_tip_gap"] > 0.105
        assert max(trial["comparisons"]["max_angular_discrepancies"].values()) < 0.00007
    # Three outer means are necessary among linear measurements on
    # arbitrary mixtures. Two plus normalization leave a free direction.
    for i, j in combinations([1, 2, 3], 2):
        _, _, v = np.linalg.svd(np.vstack([np.ones(4), true[[i, j]]]))
        a, b = [0.25 + s * 0.2 * v[-1] for s in (1, -1)]
        assert min(a) > 0 and min(b) > 0
        assert np.max(abs((a - b) @ true[:, [i, j]])) < 1e-12
        assert np.linalg.norm((a - b) @ arm.frame(true, KEYS)) > 0.02
