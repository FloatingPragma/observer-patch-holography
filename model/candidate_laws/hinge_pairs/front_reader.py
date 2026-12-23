"""Identify the angular comparison from first changes at other stations."""

from . import link_single
from collections import Counter, deque
from math import acos, pi, sqrt
import numpy as np
import sympy as sp


def paths(mate, stations):
    """Minimum number of contacts between two sets of receivers."""
    peer = mate.reshape(-1, 3) // 3
    rows = []
    for group in stations:
        steps = {i: 0 for i in group}
        work = deque(group)
        while work:
            i = work.popleft()
            for j in peer[i]:
                if j not in steps:
                    steps[j] = steps[i] + 1
                    work.append(j)
        rows.append([min(steps[j] for j in station) for station in stations])
    return np.array(rows, dtype=int)


def onsets(delta, stations, sender):
    at = delta[:, stations]

    def first(x):
        hit = np.any(x != 0, axis=tuple(range(2, x.ndim)))
        index = np.where(hit.any(axis=0), 1 + hit.argmax(axis=0), -1)
        index[sender] = 0
        return index

    return first(at), first(at.sum(axis=-1))


def forecast(ask, relaxed=False):
    """Each call requests only one outgoing row. No graph or other reports."""
    first = ask(0)

    def group(row):
        return np.array(
            [
                0 if x == 0 else next((v for v in levels if abs(v - x) <= 1), -1)
                for x in row
            ]
        )

    if relaxed:
        xs = sorted(map(int, first))
        levels = [xs[1], xs[6], xs[11]]
        if (
            xs[0] != 0
            or xs[1] <= 0
            or xs[5] - xs[1] > 1
            or xs[10] - xs[6] > 1
            or min(np.diff(levels)) < 3
        ):
            raise ValueError("No separated arrival classes")
        first = group(first)
    bins = sorted(Counter(map(int, first)).items())
    if [v for k, v in bins] != [1, 5, 5, 1] or bins[0][0] != 0:
        raise ValueError(f"Unresolved first classes {bins}")
    a, b, c = [k for k, _ in bins[1:]]
    j = int(np.flatnonzero(first == b)[0])
    second = ask(j)
    if relaxed:
        second = group(second)
    tied = sorted(x for x in Counter(zip(first, second, strict=True)).values() if x > 1)
    choices = np.flatnonzero((first == b) & (second == b))
    if not len(choices):
        raise ValueError("No third anchor")
    k = int(choices[0])
    third = ask(k)
    if relaxed:
        third = group(third)
    d = sp.sqrt(5) / 5
    scale = {0: sp.Integer(1), a: d, b: -d, c: sp.Integer(-1)}
    if any(v not in scale for row in (second, third) for v in row):
        raise ValueError("Uncalibrated arrival")
    H = sp.Matrix([[scale[v] for v in row] for row in (first, second, third)])
    M = H[:, [0, j, k]]
    if M != (1 + d) * sp.eye(3) - d * sp.ones(3):
        raise ValueError("Inconsistent anchor block")
    gram = (H.T * M.inv().applyfunc(sp.radsimp) * H).applyfunc(sp.expand)
    inv = {v: k for k, v in scale.items()}
    if any(v not in inv for v in gram):
        raise ValueError("Cannot complete to the angular chart")
    prediction = np.array([inv[v] for v in gram]).reshape(12, 12)
    if np.any((prediction == 0) != np.eye(12, dtype=bool)):
        raise ValueError("Coincident or unnormalized stations")
    return prediction, dict(anchors=[0, j, k], bins=[a, b, c], ties=tied)


def channel_test(pred, bins, signals):
    """Does the late overlap even preserve the same comparison subspace?"""
    a, b, c = bins
    D = (np.eye(len(pred), dtype=int) - (pred == c)).astype(object)
    E = ((pred == a).astype(int) - (pred == b)).astype(object)
    raw = np.array(signals, dtype=object)
    x = len(raw) * raw - raw.sum(axis=0)
    K = x @ x.T
    invariant = all(np.array_equal(K @ v, v @ K) for v in (D, E))
    # A scalar action implies K G = G tr(K G) / tr(G).
    u = np.trace(K @ D)
    v = np.trace(K @ E)
    s = np.trace(D)
    scalar = np.array_equal(5 * s * (K @ D), 5 * u * D + v * E) and np.array_equal(
        s * (K @ E), u * E + v * D
    )
    return dict(invariant=invariant, scalar=scalar)


def errors(classes, full):
    """Minimum worst error of an increasing affine clock on all observed times."""
    groups = [full[classes == k] for k in sorted(set(classes.ravel()) - {0})]
    d = 1 / sqrt(5)

    def residual(xs):
        points = [
            (x, float(v))
            for x, g in zip(xs, groups, strict=True)
            for v in (min(g), max(g))
        ]
        slopes = {
            (v - u) / (y - x) for x, u in points for y, v in points if y > x and v > u
        }

        def width(m):
            values = [t - m * x for x, t in points]
            return (max(values) - min(values)) / 2

        return round(min(map(width, slopes | {0})), 8)

    return dict(
        chord=residual([sqrt(2 - 2 * d), sqrt(2 + 2 * d), 2]),
        arc=residual([acos(d), acos(-d), pi]),
    )


def fronts(blank, mate, sites, reference, actual, onset):
    """Sum paths up to the second possible order for each receiver."""
    a = mate.reshape(-1, 3)
    peer = a // 3
    gain, h, _ = link_single.read(blank[:2].transpose(0, 1, 3, 2), peer, a % 3)
    w = 2 * gain * h
    if any(v.denominator != 1 for v in w):
        raise ValueError("Need integer transfer")
    launch = blank[0].sum(axis=-1)
    sign = np.sign(launch)
    results = {}
    for mode in ("full", "fixed_rate", "fixed_launch", "unsigned"):
        weights = np.array([int(v) for v in w], dtype=object)
        initial = launch.copy()
        if mode == "fixed_rate":
            weights[:] = weights[0]
        if mode == "fixed_launch":
            initial = sign * abs(initial[0, 0])
        coeff = weights[peer] * sign
        if mode == "unsigned":
            coeff = abs(coeff)
            initial = abs(initial)
        misses = late = unknown = checked = wrong = 0
        for i, group in enumerate(sites):
            active = np.zeros(len(peer), dtype=bool)
            active[group] = True
            wave = -2 * initial * active[peer]
            predicted = np.full(len(sites), -1)
            predicted[i] = 0
            for t in range(1, int(max(reference[i])) + 2):
                if t > 1:
                    wave = coeff * wave.sum(axis=1)[peer]
                for j in np.flatnonzero(
                    (reference[i] == t) | ((reference[i] == t - 1) & (reference[i] > 0))
                ):
                    z = wave[sites[j]]
                    if predicted[j] < 0 and np.any(z != 0):
                        predicted[j] = t
                    if mode == "full":
                        checked += z.size
                        wrong += int(np.count_nonzero(z != actual[i][t - 1, j]))
            misses += int(np.count_nonzero(predicted != onset[i]))
            late += int(np.count_nonzero(predicted > reference[i]))
            unknown += int(np.count_nonzero(predicted < 0))
        results[mode] = dict(misses=misses, later=late, unresolved=unknown)
        if mode == "full":
            results[mode].update(checked=checked, wrong=wrong)
    return results
