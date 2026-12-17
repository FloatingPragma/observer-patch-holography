"""Read six signed directions from home returns using only booked pi pulses."""

import argparse
import json
from functools import cache
from itertools import combinations
from math import isqrt, log, pi, sin, sqrt

import numpy as np

from ... import charts
from . import axis_tapes as t
from . import axis_words as w

R = 1 / sqrt(5)
K = 8 * (sin(2 * pi / 5) + sin(pi / 5)) / (15 * sqrt(5))
ODD = 2 * K**2 / 3
EVEN = (16 / 15) ** 2
PAIRS = list(combinations(range(6), 2))
KEEP = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 3), (3, 5)]
ALPHABET = np.array([-1, -R, R, 1])
N = 2**36
EPS = sqrt(2 * log(2 * 384 / 0.001) / N) + 1e-10


def routes():
    x = np.zeros((7, 6), int)
    for k, (i, j) in enumerate(t.EDGES):
        x[j] = x[i]
        x[j, k] = 1
    return x


@cache
def rotations(p):
    opp = charts._opposites()

    def half(k):
        return charts.pulse(opp[k], pi) @ charts.pulse(k, pi)

    # The native vertex gives a permutation table, never a pulse during motion.
    h = charts.booked_generators()
    v = charts.vertex(p)
    turn = np.argmax(
        np.max(abs((v @ h @ v.conj().T)[:, None] - h[None]), axis=(-1, -2)) < 1e-12,
        axis=1,
    )
    q = next(i for i in range(12) if i not in (p, opp[p]))
    cycle = [q]
    for _ in range(4):
        cycle.append(int(turn[cycle[-1]]))
    assert turn[cycle[-1]] == q and len({min(i, opp[i]) for i in cycle}) == 5
    words = []
    for i, a in enumerate(cycle):
        for b in (p, cycle[(i + 1) % 5], cycle[(i - 2) % 5]):
            words.append(half(b) @ half(a))
    words = np.array(words)
    np.testing.assert_allclose(
        words[:, 3:, 3:], np.broadcast_to(np.eye(2), (15, 2, 2)), atol=1e-13
    )
    assert abs(words[:, :3, :3].imag).max() < 1e-13
    a = words[:, :3, :3].real
    mean = a.mean(0)
    np.testing.assert_allclose((mean + mean.T) / 2, -np.eye(3) / 15, rtol=0, atol=1e-13)
    assert abs(np.linalg.norm(mean - mean.T) ** 2 / 8 - K * K) < 1e-13
    return a


def marker(team, e):
    side = t.EDGES[e][0] % 2 ^ team
    pool = rotations(t.angle_settings()[e][side])
    return pool.transpose(0, 2, 1) if side else pool


def sign(a):
    # Actual circular preparation and signed filter, summed over launch settings.
    h = charts.booked_generators()[:, :3, :3]
    d = h - h[list(charts._opposites())]
    r = a[..., None, :, :] @ h @ a[..., None, :, :].swapaxes(-2, -1)
    return np.einsum("...mij,mji->...", r, d).real / 12


def apparatus(mounted):
    src, _, initial, labels = w.apparatus(mounted)
    P = labels == 1
    u = t.native_period()
    first = np.linalg.matrix_power(u, 19) @ initial.sum(1) / sqrt(20)
    return src, P, first, np.linalg.matrix_power(u, 5)


def probabilities(p, first, u, home, e, f):
    # Both cut readings are local binary electric measurements, not site words.
    cuts = abs(routes() - routes()[home])
    h = p[:, home]
    a = first * h
    mass = float(np.linalg.norm(a) ** 2)
    x = u @ (a / sqrt(mass))
    masks = (p @ cuts[:, e], p @ cuts[:, f])
    out = np.zeros((2, 2))
    for i in (0, 1):
        y = u @ (x * (masks[0] == i))
        for j in (0, 1):
            z = u @ (y * (masks[1] == j))
            out[i, j] = np.linalg.norm(z[h]) ** 2
    return mass, out


def native_means(prob, a, b):
    # Rows and columns 0,+,-. Only a home hit yields a sign.
    ans = np.zeros((3, 3))
    for i, x in enumerate((np.eye(3)[None], a, a.transpose(0, 2, 1))):
        for j, y in enumerate((np.eye(3)[None], b, b.transpose(0, 2, 1))):
            ans[i, j] = (
                prob[0, 0]
                + prob[1, 0] * sign(x).mean()
                + prob[0, 1] * sign(y).mean()
                + prob[1, 1] * sign(y[:, None] @ x).mean()
            )
    return ans


def read(means, orientation, eps=EPS):
    even = np.array([-1, 0.5, 0.5])
    odd = np.array([0, 0.5, -0.5])
    m = float(even @ means @ even / EVEN)
    y = float(orientation * (odd @ means @ odd) / ODD)
    dm = 4 * eps / EVEN
    if m <= dm:
        raise ValueError("joint home return unresolved")
    g = y / m
    error = (eps / ODD + abs(g) * dm) / (m - dm)
    agree = np.flatnonzero(abs(ALPHABET - g) <= error)
    if len(agree) != 1:
        raise ValueError("ambiguous signed axis")
    return m, g, error, float(ALPHABET[agree[0]])


def complete(rows):
    a = np.eye(6)
    for (i, j), v in rows.items():
        a[i, j] = a[j, i] = v
    for i, j, s in [(0, 2, 1), (0, 4, 1), (3, 5, -1)]:
        if a[i, j] != s:
            raise ValueError("unresolved parallel family")
        a[j] = s * a[i]
        a[:, j] = s * a[:, i]
    return a


def minimum(g):
    # Exhaust the common twelve oriented axes. Transitivity fixes the first.
    h = charts.booked_generators()[:, :3, :3]
    j = h - h[list(charts._opposites())]
    dots = np.einsum("aij,bji->ab", j, j).real / 2
    codes = np.argmin(abs(dots[:, :, None] - ALPHABET), axis=2)
    np.testing.assert_allclose(dots, ALPHABET[codes], rtol=0, atol=1e-13)
    idx = np.arange(12**5)
    axes = [np.zeros(len(idx), int)] + [(idx // 12**i) % 12 for i in range(5)]
    mask = np.zeros(len(idx), int)
    for k, (i, j) in enumerate(PAIRS):
        mask |= (ALPHABET[codes[axes[i], axes[j]]] == g[i, j]).astype(int) << k
    bad = np.zeros(2**15, dtype=bool)
    bad[mask] = True
    bad[-1] = False
    for k in range(15):
        m = bad.reshape(-1, 2, 2**k)
        m[:, 0] |= m[:, 1]
    return min(int(i).bit_count() for i in np.flatnonzero(~bad))


def miss_bound(step, p, home):
    """Exact upper bound in 10^-12 for every possible colour and neutral input."""
    q = step.copy()
    q[np.tile(p[:, home], 2)] = 0
    # Fixed product truncates by <= one unit per real matrix entry.
    # For an exact contraction, error e in units of SCALE leads to
    # at most 2e+ceil(e^2/SCALE)+280 after truncating the square.
    err = 280
    for _ in range(10):
        q = w.fixed_product(q, q)
        err = 2 * err + (err * err + w.SCALE - 1) // w.SCALE + 280
    sq = sum(int(x) ** 2 for x in q.flat)
    num = (isqrt(sq) + 1 + err) ** 2
    bound = (num * 10**12 + w.SCALE**2 - 1) // w.SCALE**2
    assert bound <= 8
    return {"square_numerator": sq, "rounding_units": err, "trillionths": bound}


def position(means):
    # Cut probabilities in the tree rooted at launch 7, not at the receiver.
    order = abs(routes() - routes()[6])
    x = np.vstack([np.ones(7), order.T])
    freq = np.column_stack([np.ones(len(means)), (1 - means) * 15 / 16])
    return np.linalg.solve(x, freq.T).T


def moving(team, p):
    home = w.HOMES[team]
    slots = p / sqrt(20)
    u = t.native_period()
    v = slots.T @ u @ slots
    np.testing.assert_allclose(u @ slots, slots @ v, rtol=0, atol=2e-13)
    # Use a single half-turn pair. Every choice has trace -1/5.
    g = np.stack([marker(team, e)[0] for e in range(6)])
    h = charts.booked_generators()[:, :3, :3]
    det = h - h[list(charts._opposites())]
    marks = np.arange(19, 24)
    starts = np.stack([np.linalg.matrix_power(v, int(a))[:, 6] for a in marks])
    cuts = abs(routes() - routes()[6])
    # For each of the 30 preparations compute the local first-hit
    # amplitudes, leaving all seven destinations coherent.
    split = starts[:, None, :, None] * np.stack([1 - cuts.T, cuts.T], axis=-1)
    q = split.reshape(-1, 7, 2)
    hits = []
    for _ in range(1024):
        q = v @ q
        hits.append(q[:, home].copy())
        q[:, home] = 0
    hits = np.stack(hits).reshape(1024, 5, 6, 2)
    # Kraus matrices at the 1024 disjoint home outcomes.
    k = hits[..., 0, None, None] * np.eye(3) + hits[..., 1, None, None] * g
    z = np.einsum("tabij,tabkl->abijkl", k, k.conj(), optimize=True)
    y = np.einsum("abijkl,mjl,mki->ab", z, h, det, optimize=True).real / 12
    means = y.round(12)
    recovered = position(means)
    err = float(abs(recovered - abs(starts) ** 2).max())
    assert err < 1e-11
    return {
        "first_hit_means": means.tolist(),
        "position": recovered.tolist(),
        "max_position_error": err,
    }


def direct_pair(team, e, f):
    """Independent generator audit on the symmetric launch, retaining amplitudes."""
    p = (w.apparatus()[3] == 1) / sqrt(20)
    gates = [p.T @ g @ p for g in t.native()]
    for g, k in zip(t.native(), gates, strict=True):
        np.testing.assert_allclose(g @ p, p @ k, rtol=0, atol=1e-13)
    home = w.HOMES[team]
    cuts = abs(routes() - routes()[home])
    h = charts.booked_generators()[:, :3, :3]
    det = h - h[list(charts._opposites())]

    def block(x, link, j):
        if link is not None:
            side = t.EDGES[link][0] % 2 ^ team
            pool = rotations(t.angle_settings()[link][side])
            plates = np.concatenate([np.eye(3)[None], pool, pool.transpose(0, 2, 1)])
            a = plates[:, None] if j == 0 else plates[None]
            slot = t.EDGES[link][side]
        for _ in range(5):
            for layer, g in zip(w.apparatus()[0]["layers"], gates, strict=True):
                on = link is not None and any(
                    (r - 1, (s or 7) - 1) == t.EDGES[link] for r, s in layer
                )
                if on:
                    x[:, :, slot] = a @ x[:, :, slot]
                x = (g @ x.reshape(31, 31, 7, 9)).reshape(x.shape)
                if on:
                    x[:, :, slot] = a.swapaxes(-1, -2) @ x[:, :, slot]
        return x

    x = np.zeros((31, 31, 7, 3, 3), complex)
    x[:, :, home] = np.eye(3)
    y = block(x, e, 0)
    branches = []
    for i in (0, 1):
        z = block(y * (cuts[:, e] == i)[:, None, None], None, 0)
        for j in (0, 1):
            last = block(z * (cuts[:, f] == j)[:, None, None], f, 1)
            branches.append(last[:, :, home])

    def scores(a):
        r = a[:, :, None] @ h @ a.conj().swapaxes(-1, -2)[:, :, None]
        raw = np.einsum("abmij,mji->ab", r, det).real / 12
        weights = np.zeros((3, 31))
        weights[0, 0] = 1
        weights[1, 1:16] = weights[2, 16:] = 1 / 15
        return weights @ raw @ weights.T

    return sum(map(scores, branches)), scores(sum(branches))


def make(mounted=False):
    src, p, first, u = apparatus(mounted)
    step = w.constrained_step(1)
    panels = []
    for team, home in enumerate(w.HOMES):
        paths = routes() - routes()[home]
        orientation = np.sign(paths.sum(0))
        rows = {}
        records = []
        for e, f in PAIRS:
            mass, prob = probabilities(p, first, u, home, e, f)
            q = orientation[e] * orientation[f]
            a, b = marker(team, e), marker(team, f)
            s = native_means(
                prob,
                a if orientation[e] > 0 else a.transpose(0, 2, 1),
                b if orientation[f] < 0 else b.transpose(0, 2, 1),
            )
            means = s.round(12)
            m, g, error, value = read(means, q)
            assert abs(m - prob[1, 1]) < 1e-10
            rows[e, f] = value
            records.append(
                {
                    "edge_indices": [e, f],
                    "home_means": means.tolist(),
                    "joint": m,
                    "dot": g,
                    "allowance": error,
                }
            )
        direct, control = direct_pair(team, 0, 3)
        err = float(np.max(abs(direct - records[PAIRS.index((0, 3))]["home_means"])))
        assert err < 1e-11
        assert np.array([-1, 0.5, 0.5]) @ control @ np.array([-1, 0.5, 0.5]) < 0
        gram = complete({k: rows[k] for k in KEEP})
        assert all(gram[k] == v for k, v in rows.items())
        z = paths @ gram @ paths.T
        d = np.diag(z)
        dist = d[:, None] + d[None, :] - 2 * z
        # Bound the third direction before snapping any signed means
        # to their discrete alphabet. The tripod uses retained pairs only.
        raw = np.eye(6)
        allowance = np.zeros((6, 6))
        for row in records:
            i, j = row["edge_indices"]
            raw[i, j] = raw[j, i] = row["dot"]
            allowance[i, j] = allowance[j, i] = row["allowance"]
        ix = np.ix_([0, 1, 3], [0, 1, 3])
        lower = float(
            np.linalg.eigvalsh(raw[ix])[0]
            - np.linalg.eigvalsh(allowance[ix])[-1]
            - 1e-10
        )
        assert lower > 0.066
        motion = moving(team, p)
        delta = np.diff(motion["position"], axis=0)
        third = sqrt(np.linalg.eigvalsh(-delta @ dist @ delta.T / 2)[1])
        # Error vectors at each date are sums over the six edge axes,
        # with one coefficient per cut. Four differences double the
        # radius and their Frobenius error costs at most twice that.
        margin = third - 24 * (EPS + 8e-12) * 15 / 16 - 1e-10
        assert margin > 0.084
        panels.append(
            {
                "home": src["holders"][home],
                "miss_1024": miss_bound(step, p, home),
                "motion": motion,
                "raw_tripod_lower": lower,
                "motion_third_lower": margin,
                "start_probability": mass,
                "returns": records,
                "independent_12_45": {
                    "max_direct_difference": err,
                    "both_stops_omitted": control.tolist(),
                },
                "gram": gram.tolist(),
                "squared_ranges": dist.tolist(),
            }
        )
    assert panels[0]["gram"] == panels[1]["gram"]
    return {
        "source": src,
        "scope": "Geometry on conditional starts at 57. Separate moving releases from 7. Home means, no draws. Trial numbers give prospective allowances.",
        "edges": [[i + 1, j + 1] for i, j in t.EDGES],
        "retained_indices": list(map(list, KEEP)),
        "minimum_pair_questions": minimum(gram),
        "groups_trials": N,
        "mean_allowance": EPS,
        "panels": panels,
    }


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--mounted", action="store_true")
    print(json.dumps(make(a.parse_args().mounted), indent=1))
