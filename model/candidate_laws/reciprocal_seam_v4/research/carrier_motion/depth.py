"""Compare material sightings, the electric register and the strict receipts."""

import argparse
import json
from collections import Counter
from itertools import product

import numpy as np

from . import aligned, network
from .aligned import A, B
from .registration import HERE
from .slice import PEER, RADIUS

SECOND = 1597151106


def heights(mounted=False):
    inputs = network.read()
    cal = network.calibration(inputs["hand"], network.colour_bank())
    frame = np.linalg.solve(cal[2], cal[0]).T
    normal = (frame[8] + frame[10]) / (2 * A)
    assert np.isclose(normal @ normal, 1)
    np.testing.assert_allclose(
        frame[[0, 1, 2, 3, 8, 10]] @ normal, [0, 0, 0, 0, A, A], atol=1e-12
    )
    rows = []
    for row in inputs["levels"]:
        labels = network.archive(row, mounted)
        _, inc, _, _, _, _, x, _, _ = network.solve(row, cal, labels)
        assert np.isin(labels, [0, 1, 2, 3, 8, 10]).all()
        left, right = np.isin(labels, [8, 10]).astype(int).T
        raw = left - right
        z = x @ normal
        # Only the mixed contacts source the relay equation for the height.
        np.testing.assert_allclose(inc.T @ (inc @ z), A / 2 * (inc.T @ raw), atol=1e-10)
        rows.append(
            {
                "level": row["level"],
                "contacts": len(labels),
                "mixed": int(np.count_nonzero(raw)),
                "nonzero_imbalance": int(np.count_nonzero(inc.T @ raw)),
                "normal_rms": float(z.std()),
            }
        )
    return rows


def native(source, data):
    # Recompute all comparisons without using the stored nine counts.
    i, j, p, q, own, other, a, b = data["reports"].T
    assert np.all(own == 18) and np.all(other == 24)
    assert np.unique(data["writes"]).size == 2 * len(i)
    assert np.array_equal(i + j + (p == 3), a) and np.array_equal(i - j + (p == 1), b)
    bank = aligned.tables()[1]
    table = dict(zip(aligned.PORTS, bank, strict=True))
    d = np.array([table[k] for k in p])
    length = np.linalg.norm(d, axis=1)
    # Destination positions use the signed counts in the receiver chart.
    x = (a + b) * (A + B) - B
    y = (a - b) * B
    assert np.all(np.isin(p, aligned.PORTS))
    assert (np.array([PEER[k] for k in p]) == q).all()
    outcomes = Counter()
    classes = Counter()
    labels = np.select([p == 3, p == 1], ["u", "v"], default="w")
    for k in np.unique(i):
        ids = np.flatnonzero(i == k)
        ids = ids[j[ids].argsort()]
        l, r = np.triu_indices(len(ids), 1)
        s, t = ids[l], ids[r]
        assert (j[s] < j[t]).all() and (y[s] < y[t]).all()
        # Scalar range alone predicts whether the two final axial
        # readings agree. The sign of the depth change is held back.
        prediction = (length[s] > (1 + B) / 2) == (length[t] > (1 + B) / 2)
        actual = (a[s] + b[s]) == (a[t] + b[t])
        assert np.array_equal(prediction, actual)
        dx = (x[s] + x[t]) / 2 - 2 * (A + B) * k
        dy = (y[s] + y[t]) / 2 - B * (j[s] + j[t])
        dz = (y[t] - y[s]) / 2 - B * (j[t] - j[s])
        expected = (length[s] ** 2 + length[t] ** 2) / 2
        residual = expected - dx**2 - dy**2 - dz**2
        np.testing.assert_allclose(
            residual, np.where(actual, 0, (A + B) ** 2 / 4), atol=2e-12, rtol=0
        )
        for tag, mask in (
            ("closer", dz < -1e-8),
            ("further", dz > 1e-8),
            ("unchanged", abs(dz) <= 1e-8),
        ):
            outcomes[tag] += int(np.sum(actual & mask))
        outcomes["apart_axially"] += int(np.sum(~actual))
        for low, high in product("uvw", repeat=2):
            classes[low + high] += int(np.sum((labels[s] == low) & (labels[t] == high)))
    assert classes == source["strict"]["by_port_pair"]
    return dict(outcomes)


def integrate(data, origin, bank):
    # From the two long reports obtain the transverse axis. The shorter
    # report determines the negative axial direction. No stored a,b here.
    root = int(np.flatnonzero(data["names"] == origin)[0])
    at_home = 3 in data["ports"][root]
    w = -bank[2] / np.linalg.norm(bank[2])
    v = bank[0] - bank[1]
    v /= np.linalg.norm(v)
    axes = np.stack([w, v]).T * (1 if at_home else -1)
    readings = {k: s @ axes for k, s in zip(aligned.PORTS, bank, strict=True)}
    readings.update({PEER[k]: -s for k, s in readings.items()})
    coords = np.full((len(data["names"]), 2), np.nan)
    coords[root] = 0
    queue = [root]
    error = 0
    for i in queue:
        for p, j in zip(data["ports"][i], data["adjacent"][i], strict=True):
            if j < 0:
                continue
            v = coords[i] + readings[p]
            if np.isnan(coords[j, 0]):
                coords[j] = v
                queue.append(j)
            else:
                error = max(error, float(abs(coords[j] - v).max()))
    assert error < 2e-10
    return coords


def lift(x):
    centre = x.mean(axis=-2)
    z = abs(x[..., 1, 1] - x[..., 0, 1]) / 2
    return np.concatenate([centre, z[..., None]], axis=-1)


def reflect(x):
    return x * [-1, -1, 1] - [B, 0, 0]


def surveys(source, data):
    table_a, table_b = aligned.tables()
    a = integrate(data, source["receiver_offset"], table_a)
    b = integrate(data, SECOND, table_b)
    board = aligned.patch(data)
    pairs, g = aligned.pair_graph(board, RADIUS)
    start = aligned.index(board, pairs, 0, 0, RADIUS // 2)
    seen, _ = aligned.breadth_first_order(g, start)
    chosen = pairs[seen]
    first = lift(a[chosen])
    second = lift(b[chosen])
    assert np.isfinite(first).all() and np.isfinite(second).all()
    np.testing.assert_allclose(first, aligned.point(board, chosen), atol=1e-10, rtol=0)
    diff = np.linalg.norm(reflect(second) - first, axis=1)
    assert diff.max() < 1e-10
    return a, b, float(diff.max())


def journeys(source, data, a, b):
    trials = json.loads((HERE / "matched.json").read_bytes())
    assert trials["manifest_sha256"] == source["manifest_sha256"]
    names = data["names"]

    def locate(label):
        i = np.searchsorted(names, label)
        assert np.array_equal(names[i], label)
        return i

    # Electric reader knows the launch and its own chart. Each increment
    # is read against the parked copy. No subsequent sightings are inputs.
    start = locate(trials["launch"])

    def moments(i):
        x, y = b[i].T
        return np.array([x, y, x * x, y * y])

    result = []
    for rec in trials["trials"]:
        m = sum(moments(i) for i in start) / 2
        track = []
        for step in [[], *rec["electric"]]:
            for lo, hi, d, e in step:
                assert d == -e and abs(d) == 1
                i, j = locate([lo, hi])
                assert j in data["adjacent"][i]
                m -= d * (moments(j) - moments(i)) / 2
            x, y, xx, yy = m
            assert yy > y * y
            track.append([x, y, np.sqrt(yy - y * y), xx - x * x])
        track = np.array(track)
        prediction = reflect(track[:, :3])
        observed = lift(a[locate(rec["presence"])])
        residual = np.linalg.norm(prediction - observed, axis=1)
        speed = np.linalg.norm(np.diff(prediction - observed, axis=0), axis=1)
        assert residual.max() < 1e-10 and speed.max() < 1e-10
        result.append(
            {
                "writes": len(track) - 1,
                "peak_axial_variance": float(np.max(abs(track[:, 3]))),
                "position_error": float(residual.max()),
                "velocity_error": float(speed.max()),
                "shift": (prediction[-1] - prediction[0]).tolist(),
            }
        )
    assert all(r["peak_axial_variance"] < 1e-10 for r in result[:6])
    assert abs(result[6]["peak_axial_variance"] - (A + B) ** 2 / 4) < 1e-10
    return result


def run(mounted=False):
    source, data = aligned.read()
    checks = native(source, data)
    a, b, error = surveys(source, data)
    return {
        "small_spheres": heights(mounted),
        "outcomes": checks,
        "other_origin": SECOND,
        "max_frame_error": error,
        "trials": journeys(source, data, a, b),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(run(parser.parse_args().mounted), indent=2))
