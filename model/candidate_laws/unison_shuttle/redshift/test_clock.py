"""Independent owner-by-owner reconstruction of the one private seal comparison."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import memory, ports, sphere
from ...unison_spindle.law import STEP
from ...unison_weave.law import FACE, PLUS, TEST, colours
from ..fringe import journal

HERE = Path(__file__).parent


def local_signs(info, ledger, receipt):
    """Check delay and private bit for each owner after its last arrival."""
    n, t = len(info["faces"]), info["passes"]
    adj = np.zeros((n, n), dtype=int)
    adj[np.arange(n)[:, None], info["neighbors"]] = 1
    hops = shortest_path(adj, directed=False, unweighted=True)
    delay = hops.max(axis=1).astype(int) + 1
    active = ledger["hand"][:t]
    owners = []
    for h in range(n):
        seal = t + delay[h]
        assert ledger["seal"][h] == seal == receipt["receivers"][str(h)][0]
        # Earlier delivery labels carry no reading. Other owners' seal bits
        # never become inputs to this one.
        assert not np.any(ledger["hand"][t : seal - 1, h])
        bit = ledger["hand"][seal - 1, h]
        assert bit in (-1, 1)
        owners.append(bit)
    return active, delay, np.array(owners)


def after_reset(info, tape, signs):
    """Start at the latest active read, or the initial preparation if none."""
    n, t = len(info["faces"]), info["passes"]
    records = sphere._codes(info).reshape(n, t, 3)
    changed = (records // 27 != records // 3 % 3).any(axis=2)
    np.testing.assert_array_equal(changed.T, signs != 0)
    last = np.max(np.where(changed, np.arange(t) + 1, 0), axis=1)
    sides, _, slots, _ = memory.chart(info)
    colors = colours(info["level"])
    port = FACE[(colors[sides[:, 0]] ^ colors[sides[:, 1]]) - 1]
    edge = {
        (h, j): slots[h, k]
        for h, row in enumerate(info["neighbors"])
        for k, j in enumerate(row)
    }
    delta = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    hands = np.tile(PLUS, (n, 1))
    for h, start in enumerate(last):
        # Every exchange changes both owners and forces a re-preparation.
        # Thus all remaining active ticks have three turns and no exchange.
        for tick in range(start, t):
            hands[h] = STEP @ hands[h]
            for j in tape["lab"][tick, h]:
                e = edge[h, j]
                theta = delta[tick, e] if h < j else -delta[tick, e]
                hands[h] = ports.pulse(port[e], theta) @ hands[h]
    np.testing.assert_allclose(np.linalg.norm(hands, axis=1), 1, atol=1.0e-11, rtol=0)
    return hands, last


def free_read(hands, delay):
    """Advance through and including the seal write."""
    result = []
    for h, k in enumerate(delay):
        psi = np.linalg.matrix_power(STEP, k) @ hands[h]
        result.append(abs(np.vdot(TEST[h % 2], psi)) ** 2)
    return np.array(result)


def inverse_distances(info, counts):
    """Regular L1 directions from the parent adjacency eigenspace."""
    faces = np.asarray(info["faces"])
    edges = memory.chart(info)[0]
    degree = np.bincount(edges.ravel())
    np.testing.assert_array_equal(np.where(degree == 5)[0], np.arange(12))
    midpoints = np.zeros((30, 12))
    for u, v in edges:
        if u < 12:
            midpoints[v - 12, u] = 1
    np.testing.assert_array_equal(midpoints.sum(axis=1), 2)
    graph = midpoints.T @ midpoints - np.eye(12) * 5
    vals, vecs = np.linalg.eigh(graph)
    np.testing.assert_allclose(vals[-4:-1], np.sqrt(5))
    parent = vecs[:, -4:-1]

    def unit(x):
        return x / np.linalg.norm(x, axis=1, keepdims=True)

    xyz = unit(np.vstack([parent, midpoints @ parent]))
    directions = unit(xyz[faces].sum(axis=1))
    points = np.vstack([xyz, unit(xyz[edges].sum(axis=1))])
    source = (
        np.concatenate(
            [
                12 * counts["dark"][-1].astype(float) / degree,
                0.9 * (counts["misses"][-1] @ np.array([3.0, 2.0])),
            ]
        )
        / 4096.0
    )
    return np.column_stack(
        [
            (1 / np.linalg.norm(directions[:, None] - r * points, axis=-1)) @ source
            for r in (1, 0.5)
        ]
    )


def coefficients(hands):
    """Resolve constant and oscillating parts from three consecutive free ticks."""
    poles = np.exp(-1j * np.pi / 6 * np.array([0.0, 1.0, (3 + np.sqrt(5)) / 2]))
    vandermonde = poles[None, :] ** np.arange(3)[:, None]
    view = TEST[np.arange(len(hands)) % 2].conj()
    amp = []
    for _ in range(3):
        amp.append(np.sum(view * hands, axis=1))
        hands = hands @ STEP.T
    return np.linalg.solve(vandermonde, np.array(amp)).T


def crosscheck_profile(name, row, modes, sign, delay, nominal, z):
    a, b, c = modes.T
    ratio = (3 + np.sqrt(5)) / 2
    units = np.pi * delay / 6

    def amplitude(g):
        phase = units * (g * z - 1)
        return np.abs(a + b * np.exp(1j * phase) + c * np.exp(1j * ratio * phase))

    def outcome(p):
        return np.where(sign > 0, p, 1 - p)

    def log_ratio(p):
        # One factor per home in each arm. Pair A and B by matched start.
        bit = np.log(outcome(nominal) / outcome(p))
        return (
            bit.reshape(*bit.shape[:-1], 16, 2, 80)
            .sum(axis=-1)
            .mean(axis=-1)
            .sum(axis=-1)
        )

    def expected(p, q):
        return (p @ np.log(p / q) + (1 - p) @ np.log((1 - p) / (1 - q))) / 2

    np.testing.assert_allclose(amplitude(0) ** 2, nominal, atol=1.0e-11, rtol=0)

    # An extra revolution of the fast block in each reference interval
    # vanishes at integer delays. Fractional shifts need a chosen branch.
    def alias(g):
        turns = delay * (1 - g * z)
        return (
            abs(
                a
                + b * np.exp(-1j * turns * np.pi / 6)
                + c * np.exp(-1j * turns * (ratio * np.pi / 6 + 2 * np.pi))
            )
            ** 2
        )

    np.testing.assert_allclose(alias(0), nominal, atol=1.0e-11, rtol=0)
    assert abs(alias(0.01) - amplitude(0.01) ** 2).max() > 0.01
    grid = np.arange(-500, 501) / 5000
    all_scores = np.concatenate(
        [log_ratio(amplitude(g[:, None]) ** 2) for g in np.array_split(grid, 20)]
    )
    np.testing.assert_allclose(row["points"], all_scores, atol=1.0e-8, rtol=0)
    np.testing.assert_allclose(
        row["stopped"], log_ratio(abs(a + b + c) ** 2), atol=1.0e-8, rtol=0
    )
    np.testing.assert_allclose(row["rms"], np.linalg.norm(z) / np.sqrt(len(z)))
    for g in (-0.1, -0.05, -0.01, 0.01, 0.05, 0.1):
        p = amplitude(g) ** 2
        checks = row["checks"][str(g)]
        np.testing.assert_allclose(
            [checks["observed"], checks["expected"], checks["expected_reverse"]],
            [log_ratio(p), expected(nominal, p), expected(p, nominal)],
            atol=1.0e-8,
            rtol=0,
        )
    # Independent secant enclosure for every excluded cell. With f the
    # observed probability, L = const - sum(log f)/2. For the positive
    # outcome f=|A|^2, so (f'/f)^2 <= 4|A'|^2 / f. For a negative sign
    # bound |f'| <= 2|A'| using |A| <= 1. The remaining term is |f''|/f.
    width = 1 / 5000
    speed = np.abs(units * z) * (abs(b) + ratio * abs(c))
    curvature = (
        2
        * (units * z) ** 2
        * (abs(a * b) + ratio**2 * abs(a * c) + (ratio - 1) ** 2 * abs(b * c))
    )
    saved_bounds = np.array(row["bin_lower"])
    assert (saved_bounds <= np.minimum(all_scores[:-1], all_scores[1:]) + 1.0e-8).all()
    rejected = saved_bounds > np.log(200)
    kept = np.zeros(1000, bool)
    for lo, hi in row["intervals"]:
        kept[round(500 + 5000 * lo) : round(500 + 5000 * hi)] = True
    assert np.array_equal(kept, ~rejected)
    for ix in np.array_split(np.where(rejected)[0], 10):
        mid = amplitude(grid[ix, None] + width / 2)
        error = width * speed / 2
        assert (mid[:, sign > 0] > error[sign > 0]).all()
        floor = np.where(sign > 0, (mid - error) ** 2, 1 - (mid + error) ** 2)
        assert floor.min() > 0
        upper = (
            curvature / floor + 4 * speed**2 / np.where(sign > 0, floor, floor**2)
        ).sum(axis=1) / 2
        # L'' <= M implies L is above its chord minus M*width^2/8.
        lower = np.minimum(all_scores[ix], all_scores[ix + 1]) - upper * width**2 / 8
        assert lower.min() > np.log(200) + 1.0e-7, name
    return np.delete(all_scores, 500)


def test_seal_readings():
    data = json.loads((HERE / "results.json").read_bytes())
    assert data["plan"] == journal.digest(HERE / "PLAN.md")
    assert data["manifest"] == journal.MANIFEST
    meta = journal.manifest()
    receipts = json.loads((journal.ROOT / "receipts.json").read_bytes())
    assert set(meta["cases"]) == set(data["cases"]) == set(receipts)
    keys = sorted(meta["cases"])
    assert all(
        left[:-1] == right[:-1] and (left[-1], right[-1]) == ("a", "b")
        for left, right in zip(keys[::2], keys[1::2])
    )
    panel = []
    before_seal = []
    for key in keys:
        # Check the committed reports and every local seal before extracting
        # the owners' separate signs. No simulator preparation seed is used.
        info, tape, counts, receipt = journal.receive(meta, key, all_homes=True)
        assert receipt == receipts[key]
        with np.load(journal.ORIGINAL / key / "versions.npz") as book:
            active, delay, sign = local_signs(info, dict(book), receipt)
        before_seal.append(np.count_nonzero(active))
        row = data["cases"][key]
        np.testing.assert_array_equal([delay, sign], [row["delay"], row["sign"]])
        hands, _ = after_reset(info, tape, active)
        coef = coefficients(hands)
        saved = np.array(row["coefficients"])
        np.testing.assert_allclose(
            coef, saved[:, :, 0] + 1j * saved[:, :, 1], atol=2.0e-11, rtol=0
        )
        source = inverse_distances(info, counts)
        np.testing.assert_allclose(source, row["potential"], atol=1.0e-11, rtol=0)
        panel.append((coef, sign, delay, free_read(hands, delay), source))
    # Each pair shares the hand stream. In the arm with fewer active
    # readings, some seal draws coincide with the other's active draws.
    # Never condition the paired test on the other arm's active signs.
    offset = abs(np.diff(np.reshape(before_seal, (16, 2)), axis=1))
    assert np.minimum(offset, 80).sum() == 1113
    assert np.maximum(80 - offset, 0).sum() == 167
    modes, sign, delay, nominal, maps = [np.concatenate(x) for x in zip(*panel)]
    summary = data["nominal"]
    assert len(sign) == summary["n"] == 2560 and (sign > 0).sum() == summary["plus"]
    assert list(np.unique(delay)) == summary["delay"] == [12]
    np.testing.assert_allclose(
        [nominal.sum(), np.sqrt(2 * nominal @ (1 - nominal))],
        [summary["expected"], summary["sd_upper"]],
    )
    maps = maps.reshape(32, 80, 2)
    z = (maps - maps.mean(axis=1, keepdims=True)).reshape(-1, 2)
    scale = abs(z).max(axis=0)
    np.testing.assert_allclose(scale, data["source_scale"])
    z /= scale
    np.testing.assert_allclose(np.corrcoef(z.T)[0, 1], data["correlation"])
    np.testing.assert_allclose(data["grid"], np.arange(-500, 501) / 5000, atol=1.0e-16)
    np.testing.assert_allclose(data["threshold"], np.log(200))
    scores = [
        crosscheck_profile(name, data["profiles"][name], modes, sign, delay, nominal, w)
        for name, w in zip(("1.0", "0.5"), z.T)
    ]
    anti = np.log(np.mean(np.exp(-np.array(scores))))
    np.testing.assert_allclose(anti, data["log_against_zero"], rtol=0, atol=1.0e-8)
    assert anti < np.log(100)
