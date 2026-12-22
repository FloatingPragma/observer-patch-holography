"""Verify unreached reporters and two stronger reach controls on the other delivery."""

from hashlib import sha256
import json
from math import exp, fsum, log
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from . import surveys
from ...chime import sphere
from ...unison_weave.transport import face

HERE = Path(__file__).parent


def layout(info):
    n = len(info["faces"])
    edges = {}
    for i, row in enumerate(info["faces"]):
        for a, b in zip(row, row[1:] + row[:1], strict=True):
            edges.setdefault(tuple(sorted((a, b))), []).append(i)
    pair = [tuple(edges[e]) for e in sorted(edges)]
    index = {edge: k for k, edge in enumerate(pair)}
    assert len(index) == 1920 and all(i < j for i, j in pair)
    # Precompute the ballot tie-break once. Each priority sort below is stable.
    ballots = info["ballots"]
    keys = [sorted([ballots[i], ballots[j]], reverse=True) for i, j in pair]
    base = np.array(sorted(range(len(pair)), key=keys.__getitem__, reverse=True))
    sides = np.array(
        [
            [index[tuple(sorted((i, j)))] for j in row]
            for i, row in enumerate(info["neighbors"])
        ]
    )
    rings = []
    for v in range(642):
        links = face(info, v)
        assert all(v in info["faces"][i] for i, j in links)
        rings.append(
            (
                [index[min(i, j), max(i, j)] for i, j in links],
                [1 if i < j else -1 for i, j in links],
                [i for i, _ in links],
            )
        )
    assert all(len(ids) in (5, 6) for ids, _, _ in rings) and sides.shape == (n, 3)
    return pair, base, sides, rings


def forward(first, order, pairs):
    """A single legal total order suffices. Disjoint gates commute."""
    flags = first.tolist()
    for k in order.tolist():
        i, j = pairs[k]
        flags[i] = flags[j] = flags[i] | flags[j]
    return np.array(flags, dtype=np.uint8)


def masks(info, tape):
    pair, base, sides, rings = layout(info)
    low, high = np.array(pair).T
    peers = np.asarray(info["neighbors"])
    T = info["passes"]
    digits = sphere._codes(info).reshape(len(peers), T, 3)
    words = digits[:, 1:-1, 2].T.astype(np.int8)
    slots = tape["lab"][1:-1, :, 2]
    # Higher home's last word gives both closing loads. Its peer's gain
    # relative to it, if nonzero, gives the lower-home winner sign.
    high_word = words[:, high]
    both = (slots[:, low] == high) & (slots[:, high] == low)
    R = np.where(both, high_word % 3 - high_word // 3 % 3, 0)
    assert np.all((R == 0) | (R == np.sign(tape["lo"][1:-1] - tape["hi"][1:-1])))
    terminal = int(np.count_nonzero(R))
    # Labels with no active sign have no nonzero u and need no propagation.
    reach = np.zeros((T - 2, len(peers)), dtype=np.uint8)
    for t in np.flatnonzero(R.any(axis=1)):
        winners = R[t]
        active = np.flatnonzero(winners)
        i, j = low[active], high[active]
        loads = words[t] // 3 % 3
        alternate = loads.copy()
        alternate[i], alternate[j] = loads[j], loads[i]
        assert np.all(loads[i] - loads[j] == winners[active])
        touched = np.zeros(len(peers), bool)
        touched[i] = touched[j] = True
        assert touched.sum() == 2 * len(active)
        assert np.array_equal(touched, loads != alternate)

        def schedule(stock, close):
            delta = stock[low] - stock[high]
            cost = abs(delta) / 2 - delta * close
            order = base[np.argsort(cost[base], kind="stable")]
            ranking = np.empty_like(order)
            ranking[order] = np.arange(len(order))
            slots = np.take_along_axis(
                peers, np.argsort(ranking[sides], axis=1), axis=1
            )
            return order, slots

        instrument = tape["close"][t + 1]
        actual, visits = schedule(loads, instrument)
        assert np.array_equal(visits, tape["lab"][t + 2])
        flipped, different = schedule(alternate, instrument - winners)
        changed = np.any(visits != different, axis=1)
        adjacent = np.any(touched[peers], axis=1)
        assert np.all(~changed | adjacent | touched)
        # Bit 0 starts from both source endpoints. Bit 1 also permits an
        # appointment signal. Bit 2 also permits any first neighbour.
        first = np.where(touched, 7, np.where(changed, 6, np.where(adjacent, 4, 0)))
        reach[t] = forward(first, actual, pair) | forward(first, flipped, pair)
    u = np.empty((T - 2, len(rings)), np.int8)
    flags = np.empty_like(u)
    for v, (ids, sign, homes) in enumerate(rings):
        u[:, v] = R[:, ids] @ np.array(sign, np.int8)
        flags[:, v] = np.bitwise_and.reduce(reach[:, homes], axis=1)
    keep = [(u != 0) & ((flags & bit) == 0) for bit in (1, 2, 4)]
    assert np.all(~keep[2] | keep[1]) and np.all(~keep[1] | keep[0])
    # Four consecutive marked homes on a 5- or 6-cycle leave at most two,
    # both adjacent to marked homes. Each attends every contact.
    assert not keep[2].any()
    return u, keep, terminal


def log_value(t, u, reports, length):
    a = reports[..., 1]
    b = reports[..., 3]
    statistic = np.bincount(t, u * (0.4 * a - 0.6 * b), minlength=length)
    logs = []
    for scale in (2.0**-n for n in range(2, 10)):
        for sign in (-1, 1):
            p = log(2) - np.logaddexp(0, -2 * scale * sign * statistic)
            logs.extend((fsum(p[:63]), fsum(p)))
    peak = max(logs)
    return peak + log(fsum(exp(x - peak) for x in logs) / len(logs))


def measure(u, keep, rate):
    t, corner = np.nonzero(keep)
    a = u[t, corner].astype(float)
    current, following = (rate[t + shift, corner] for shift in (1, 2))
    norm = fsum(a * a)
    terms = []
    variance = 0
    for offset, divisor, weight in ((0, 9, 0.4), (2, -6, -0.6)):
        x = following[:, offset] + 1j * following[:, offset + 1]
        coefficient = weight * a * (1 - np.exp(-1j * a / divisor))
        terms.extend((x * coefficient).imag)
        variance += 3 * fsum(np.abs(coefficient) ** 2)
    return dict(
        count=len(t),
        mask=sha256(keep.tobytes()).hexdigest(),
        same=log_value(t, a, current, len(u)),
        next=log_value(t, a, following, len(u)),
        response=fsum(terms) / norm,
        se=np.sqrt(variance) / norm,
        norm=norm,
    )


def one(info, tape):
    u, keep, terminal = masks(info, tape)
    return dict(
        writes=info["passes"],
        terminal=terminal,
        exposed=int(np.count_nonzero(u)),
        **measure(u, keep[0], tape["rate"]),
    ), [int(x.sum()) for x in keep]


def run(*roots):
    data = json.loads((HERE / "missed.json").read_bytes())
    assert data["plan"] == sha256((HERE / "MISSED_PLAN.md").read_bytes()).hexdigest()
    assert data["threshold"] == 800
    assert abs(data["cutoff"] - NormalDist().inv_cdf(1 - 0.01 / 8)) < 1e-12
    for (name, row), path in zip(data["histories"].items(), roots, strict=True):
        info, tape, digest = surveys.open_survey(path, 1279)
        assert digest == row["manifest"]
        observed, counts = one(info, tape)
        print(name, "source / changed slots / all neighbours", counts, flush=True)
        for k, v in observed.items():
            if isinstance(v, str | int):
                assert row[k] == v, (k, v, row[k])
            else:
                np.testing.assert_allclose(v, row[k], rtol=1e-9, atol=1e-10)
        del info, tape


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
