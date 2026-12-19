"""Receiver zero audit using only delivered words and meter calibration."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...chime import memory, sphere
from .. import records

HERE = Path(__file__).parent
ROOT = HERE / "sample"


def receipt(key, pin):
    """Check the archive and extract a single receiver's own evidence."""
    base = ROOT / key
    for name, digest in pin["files"].items():
        assert sha256((base / name).read_bytes()).hexdigest() == digest
    log = json.loads((base / "home.json").read_bytes())
    with np.load(base / "pass.npz") as t, np.load(base / "versions.npz") as b:
        info, tape, hands, seal = records.deliver(log, dict(t), dict(b), 0)
    assert seal["receiver"] == 0 and "seed" not in info
    assert info["passes"] == pin["writes"] == len(hands)
    assert all(k == 3 for k in info["stop_flags"][:-1])
    assert info["stop_flags"][-1] == 0 and set(info["final_loads"]) == {1}
    return info, tape, seal


def oriented(info):
    """Orient consistently by following each lower home's triangular boundary."""
    faces = np.array(info["faces"])
    edges, _, slots, _ = memory.chart(info)
    n, m = len(faces), len(edges)
    incident = np.zeros((m, faces.max() + 1), int)
    degree = np.bincount(faces.ravel())
    low, high = np.empty((2, m), int)
    address = np.full((n, n), -1, int)
    for h, row in enumerate(info["neighbors"]):
        for k, j in enumerate(row):
            e = slots[h, k]
            address[h, j] = e
            if h < j:
                low[e], high[e] = h, j
                incident[e, faces[h, k]] = 1
                incident[e, faces[h, (k + 1) % 3]] = -1
    assert np.all(address == address.T)
    np.testing.assert_array_equal(abs(incident).sum(1), 2)
    np.testing.assert_array_equal(abs(incident).sum(0), degree)
    # Each native report starts on the least home and uses the lesser
    # of its two neighbours touching this corner. Its first crossing
    # is positive in the native column. Recover its orientation once.
    signs = []
    for corner in range(len(degree)):
        homes = np.flatnonzero((faces == corner).any(1))
        h = homes[0]
        j = min(set(info["neighbors"][h]) & set(homes))
        signs.append(incident[address[h, j], corner])
    D = np.zeros((n, m), int)
    D[low, np.arange(m)] = 1
    D[high, np.arange(m)] = -1
    np.testing.assert_array_equal(D @ incident, 0)
    return edges, degree, incident, np.array(signs), D, low, high


def transfers(info, tape, low, high):
    """Use the higher endpoint's word even when the order changes."""
    T = info["passes"]
    table = sphere._codes(info).reshape(len(info["faces"]), T, 3).astype(int)
    partner = tape["lab"][:, high]
    index = partner == low[:, None]
    np.testing.assert_array_equal(index.sum(2), 1)
    words = table[high, np.arange(T)[:, None], index.argmax(2)]
    old, other = words // 27, words // 9 % 3
    new, peer = words // 3 % 3, words % 3
    total = old + other
    # Odd spare at the higher home iff its own offer won.
    np.testing.assert_array_equal(
        new, total // 2 + (total % 2) * (tape["lo"] < tape["hi"])
    )
    np.testing.assert_array_equal(new + peer, total)
    return old - new, old, other, total % 2


def check_prefix(route, arm, info, flux, low, high):
    """Compare every high-end change with the required disjoint matching."""
    charge = np.array(info["initial_loads"]) - 1
    assert (charge == 1).sum() == (charge == -1).sum() == 11
    ids = {tuple(pair): i for i, pair in enumerate(zip(low, high))}

    def check(t, moves):
        previous = charge.copy()
        touched = set()
        expected = np.zeros(len(low), int)
        for src, dst in moves:
            assert (
                src not in touched
                and dst not in touched
                and charge[src]
                and not charge[dst]
            )
            touched.update([src, dst])
            k = ids[tuple(sorted([src, dst]))]
            expected[k] = charge[src] * np.sign(src - dst)
            charge[src], charge[dst] = 0, charge[src]
        # Even if the two adjacent intended swaps occur at opposite
        # ends of a write, no inactive seam can see opposite signs.
        for before in (previous, charge):
            for after in (previous, charge):
                assert (before[low] * after[high] >= 0).all()
        np.testing.assert_array_equal(flux[t], expected)

    for t, move in enumerate(route["moves"]):
        check(t, [move])
    assert len(route["moves"]) == 36
    rings = [np.array(r) for r in route["rings"]]
    assert list(map(len, rings)) == [6, 16, 6, 16]
    assert len(set(np.concatenate(rings))) == 44
    occupied = np.zeros(80, int)
    support = np.zeros(80, int)
    for pos, sign, parity in zip(rings, [1, 1, -1, -1], route["parity"], strict=True):
        support[pos] = sign
        occupied[pos[parity::2]] = sign
    assert np.all(support[low] * support[high] >= 0)
    np.testing.assert_array_equal(occupied, charge)
    for t in range(192):
        step = {"forward": 1, "backward": -1, "wait": 0, "return": (-1) ** t}[arm]
        moves = []
        if step:
            for pos in rings:
                active = np.flatnonzero(charge[pos])
                assert len(active) * 2 == len(pos)
                moves.extend(
                    zip(pos[active], pos[(active + step) % len(pos)], strict=True)
                )
        check(t + 36, moves)
    np.testing.assert_array_equal(charge, occupied)


def path_readings(info, tape, route, arm):
    edges, degree, oriented_edges, signs, D, low, high = oriented(info)
    flux, old, other, odd = transfers(info, tape, low, high)
    assert np.max(abs(flux)) == 1
    np.testing.assert_array_equal((D @ flux.sum(axis=0)) + info["initial_loads"], 1)
    assert np.count_nonzero(abs(old - other) == 2) == 11
    if arm != "quiet":
        check_prefix(route, arm, info, flux, low, high)
        assert odd[:228][flux[:228] != 0].all()
        dummy = (tape["lo"][:228] > tape["hi"][:228])[odd[:228] == 0]
        assert np.unique(dummy).size == 1
        assert np.max(abs(old[:228] - other[:228])) == 1
    path = route["path"]
    assert [path[0], path[-1]] == [15, 29] and len(set(path)) == 6
    np.testing.assert_array_equal(degree[[15, 29]], 6)
    w = np.zeros(len(low), int)
    for u, v, weight in zip(path[:-1], path[1:], route["weights"], strict=True):
        (edge,) = np.where((edges == sorted((u, v))).all(axis=1))[0]
        assert oriented_edges[edge, v] == weight
        w[edge] = weight
    # Both native imaginary readings contribute with the same sign.
    # Consistent surface orientation reverses the first trace only.
    ends = w @ oriented_edges
    np.testing.assert_array_equal(np.flatnonzero(ends), [15, 29])
    np.testing.assert_array_equal(ends[[15, 29]], [-1, 1])
    np.testing.assert_array_equal(signs[[15, 29]], [-1, 1])
    projection = np.zeros(len(degree))
    projection[[15, 29]] = 1 / 3
    np.testing.assert_allclose(2 * ends * signs / degree, projection)
    Z = tape["rate"] @ np.array([0.0, 0.4, 0.0, -0.6])
    kick = Z @ projection
    J = flux @ w
    means = (tape["lo"] + tape["hi"]) / 2
    Y = np.concatenate([means[1:], tape["close"][-1:]])
    S = Y @ w
    if arm != "quiet":
        expected = {
            "forward": 2,
            "backward": -2,
            "wait": 0,
            "return": np.tile([2, -2], 96),
        }
        np.testing.assert_array_equal(J[36:228], expected[arm])
    return J, kick, S, (Y**2).sum(axis=1)


def calibrated_tail(norm2, K, lower):
    """Poisson mixture of central chi-square tails, no field trajectory."""
    from scipy.special import gammainc, gammaincc, gammaln, logsumexp

    # Y has 120 independent edge errors of variance 3. The noncentrality
    # of ||Y||^2/3 is ||E||^2/3 = 4K. Mix on Poisson(2K).
    mu = 2 * K
    radius = 16 * np.sqrt(mu) + 100
    index = np.arange(max(0, int(mu - radius)), int(mu + radius) + 1)
    if mu == 0:
        index = np.array([0])
        weights = np.ones(1)
    else:
        lw = index * np.log(mu) - mu - gammaln(index + 1)
        weights = np.exp(lw - logsumexp(lw))
    gamma = gammaincc if lower else gammainc
    return weights @ gamma(60 + index, norm2 / 6)


def verify_cuts(row, S, norm2, arm):
    from scipy.special import ndtr

    tail = 0.01 / (25 * 4)
    cuts = sorted(map(int, row["cuts"]))
    assert cuts == ([len(S)] if arm == "quiet" else [36, 84, 132, 180, 228, len(S)])
    for t in cuts:
        cut = row["cuts"][str(t)]
        np.testing.assert_allclose(cut["norm2"], norm2[t - 1], rtol=1.0e-11)
        a, b = cut["S"]
        reading = S[t - 1]
        np.testing.assert_allclose(
            ndtr((np.array([a, -b]) + [-reading, reading]) / np.sqrt(15)),
            tail,
            rtol=1.0e-8,
        )
        low, high = cut["K"]
        assert 0 <= low < high
        for K, left in ((low, True), (high, False)):
            prob = calibrated_tail(norm2[t - 1], K, left)
            if K == 0:
                assert prob >= tail
            else:
                np.testing.assert_allclose(prob, tail, rtol=5.0e-7, atol=1.0e-12)


def diagnostic(J, kick, S):
    """Use cumulative sums. The shared starting field is exactly zero."""
    n = len(S)
    index = np.arange(1, n + 1)
    covariance = 15 * np.eye(n) + (78 / 225) * np.minimum.outer(index, index)
    w = S - np.cumsum(J - kick)
    return w @ np.linalg.solve(covariance, w)


def test_receiver_zero():
    route = json.loads((HERE / "route.json").read_bytes())
    payload = (ROOT / "manifest.json").read_bytes()
    assert (
        sha256(payload).hexdigest()
        == "f4769200b66a07e55e9062dea42d56ff130cb88f170ba048eea7bd2c162120f7"
    )
    meta = json.loads(payload)
    assert meta["route"] == sha256((HERE / "route.json").read_bytes()).hexdigest()
    saved = json.loads((HERE / "result.json").read_bytes())
    receipts = json.loads((ROOT / "receipts.json").read_bytes())
    arms = {"quiet", "forward", "backward", "wait", "return"}
    assert sum(len(r["cuts"]) for r in saved["cases"].values()) == 25
    assert saved["tail"] == 0.01 / (25 * 4)
    assert (
        set(meta["cases"])
        == set(saved["cases"])
        == {f"shuttle/L1-4912/{arm}" for arm in arms}
    )
    for key, pin in meta["cases"].items():
        arm = key.split("/")[-1]
        info, tape, seal = receipt(key, pin)
        assert receipts[key][0] == seal
        row = saved["cases"][key]
        J, kick, S, norm2 = path_readings(info, tape, route, arm)
        assert row["writes"] == len(S)
        np.testing.assert_array_equal(row["path_flux"], J)
        np.testing.assert_allclose(row["loop"], kick, rtol=0, atol=1.0e-11)
        np.testing.assert_allclose(row["path_meter"], S, rtol=0, atol=1.0e-11)
        verify_cuts(row, S, norm2, arm)
        from scipy.special import gammaincc

        tests = dict(
            balance=diagnostic(J, kick, S),
            omit_transfers=diagnostic(0 * J, kick, S),
            omit_loops=((S - np.cumsum(J)) ** 2).sum() / 15,
        )
        for label, stat in tests.items():
            assert row[label]["df"] == len(S)
            np.testing.assert_allclose(stat, row[label]["chi2"], rtol=1.0e-11)
            np.testing.assert_allclose(
                gammaincc(len(S) / 2, stat / 2),
                row[label]["upper"],
                rtol=1.0e-9,
                atol=1.0e-200,
            )
        if arm == "quiet":
            # The unexpectedly small residual in the original history
            # should remain visible, including under both service orders.
            assert 0.00094 < 1 - row["balance"]["upper"] < 0.00095
            continue
        assert row["moves"] == (0 if arm == "wait" else 22 * 192)
        A, B = row["cuts"]["36"], row["cuts"]["228"]
        finish = row["cuts"][str(len(S))]
        change = np.asarray(B["S"]) - A["S"][::-1]
        cost = np.asarray(finish["K"]) - A["K"][::-1]
        np.testing.assert_allclose(change, row["path_change"])
        np.testing.assert_allclose(cost, row["terminal_change"])
        if arm in ("wait", "return"):
            assert change[0] < 0 < change[1] and cost[0] < 0 < cost[1]
            continue
        sign = 1 if arm == "forward" else -1
        assert min(sign * change) > 0 and cost[0] > 0
        # Simultaneous endpoint intervals resolve the predicted sign in
        # every complete block. Check against the worst allowed loop kick.
        readings = np.array(
            [
                np.sort(sign * np.array(row["cuts"][str(t)]["S"]))
                for t in range(36, 229, 48)
            ]
        )
        assert min(readings[1:, 0] - readings[:-1, 1]) > 48 * (2 - 1.6)
        floor = readings[-1, 0] + sign * J[228:].sum() - 1.6 * (len(J) - 228)
        assert floor > 283.67
        assert min(sign * np.asarray(finish["S"])) > floor
        assert finish["K"][1] >= floor**2 / 60
