"""Read two one-corner tapes and infer the motion before opening launch labels."""

import json
from math import exp, log, pi

import numpy as np
from scipy.spatial import cKDTree

from . import (
    aligned,
    depth,
    destinations,
    ends,
    free_ranges,
    fringes,
    mark_depth,
    pulse_source,
    reply_chart,
    visit_clock,
)
from . import (
    reply_pulse as rp,
)
from .registration import digest


def decode(calibration, names, tapes):
    # The same search domain for every trace. No group, order, launch
    # roster, dictionaries of ends or positions are used in this step.
    distances, index = cKDTree(calibration).query(
        np.asarray(tapes, float), k=2, p=np.inf
    )
    assert np.max(distances[:, 0]) <= 1 and np.min(distances[:, 1]) > 21
    return names[index[:, 0]], int(distances[:, 0].max()), int(distances[:, 1].min())


def project(src, board, bank):
    # Team-specific origin, calibrated baselines and signs. Use neither
    # the other team's positions nor a supplied height for the mark.
    origin = src["receiver_offset"] if bank == 0 else depth.SECOND
    x = (
        destinations.chart(board, origin, ends.calibration()[bank], bool(bank))[:, :2]
        / aligned.B
    )
    probes = np.searchsorted(board[0], mark_depth.LANDMARKS[bank])
    return x, x[probes]


def estimate(x, w, probes):
    # Three expected readings of the squared range at planar stations.
    f = np.sum((x[:, None] - probes) ** 2, axis=2)
    averages = w @ f
    if (w > 0).sum() == 1:
        # Zero variance at a single point, with a finite precision guard.
        z = x[w.argmax()]
        assert abs(np.sum((z - probes) ** 2, axis=1) - averages).max() < 1e-10
        return np.r_[z, 0.0]
    return mark_depth.locate(averages[None], probes)[0]


def single_data(named, book, n):
    # Decode frequencies into multiples of 2^-n. A whole zero column
    # (e.g. no pulse from E at stop five) is allowed.
    labels = [int(named[k]) for k, c in book]
    counts = np.array([c for k, c in book])
    assert (
        len(np.unique(labels)) == len(labels) and counts.sum() == pulse_source.SAMPLES
    )
    frequencies = counts / counts.sum()
    units = np.rint((2**n) * frequencies).astype(int)
    assert sum(units) == 2**n
    return labels, frequencies, units


def local_results(tape, calibration, src, board, bank):
    named, first, second = decode(calibration, board[0], tape["tapes"])
    x, probes = project(src, board, bank)
    locations = []
    weights = []
    labels = []
    for n, record in enumerate(tape["single"] + [tape["monitored_five"]]):
        k = n if n < len(tape["single"]) else 5
        found, raw, units = single_data(named, record, k)
        holders = x[np.searchsorted(board[0], found)]
        weight = units / (2**k)
        locations.append([estimate(holders, s, probes) for s in (raw, weight)])
        labels.append(dict(zip(found, units.tolist(), strict=True)))
        weights.append(float(np.max(abs(raw - weight))))
    leaves = []
    for trial in tape["leaves"]:
        rows = []
        for record in trial:
            assert sum(v for _, v in record) == pulse_source.COPIES
            holders = sorted(int(named[k]) for k, _ in record)
            pos = x[np.searchsorted(board[0], holders)]
            rows.append(
                (holders, estimate(pos, np.full(len(pos), 1 / len(pos)), probes))
            )
        assert [len(u[0]) for u in rows] == [2, 4, 2]
        assert sorted(rows[0][0] + rows[2][0]) == rows[1][0]
        leaves.append(rows)
    # First reveal of the named small tree and association of anonymous
    # trials to the earlier trials. No measured coordinate is changed.
    assert set().union(*labels) == set(rp.NAMES)
    dyadic = np.array([[row.get(a, 0) for a in rp.NAMES] for row in labels])
    assert len(tape["reveal"]) == len(set(tape["reveal"])) == len(leaves)
    keyed = dict(zip(tape["reveal"], leaves, strict=True))
    places = np.array([[s for _, s in keyed[i]] for i in sorted(keyed)])
    sites = {i: [v[0][0], v[2][0]] for i, v in keyed.items()}
    return (
        np.array(locations),
        places,
        sites,
        dyadic,
        {
            "receiver": rp.CENTRES[bank],
            "different_tapes": len(set(named)),
            "maximum_residual_units": first,
            "nearest_competitor_units": second,
            "max_single_frequency_error": round(max(weights), 9),
        },
    )


def check_positions(sites):
    raw, endpoints = free_ranges.restore()
    _, _, saved, _, even = fringes.read()
    for k, landing in endpoints.items():
        j = np.searchsorted(even, k)
        for row in saved["local"]["traces"]:
            assert sorted(row["identified"][j]) == sites[k][0]
        assert sorted(landing) == sites[k][1]
    assert len(endpoints) == 59
    return raw["manifest_sha256"]


def frame(tree, leaves):
    # Four paired records of a single connected free release. Use the
    # inferred means. Hold out all the independent paired-leaf signals.
    q = tree[:, [1, 2, 5, 6], 1]
    # Centre the four references before solving. The baselines are much
    # shorter than either observer's distance from the seven holders.
    steps = q[:, 1:] - q[:, :1]
    fitted = np.linalg.solve(steps[0], steps[1])
    assert abs(fitted @ fitted.T - np.eye(3)).max() < 1e-10
    a, _, v = np.linalg.svd(steps[0].T @ steps[1])
    rot = a @ v
    t = q[1, 0] - q[0, 0] @ rot
    transform = np.vstack((rot, t))
    assert abs(rot @ rot.T - np.eye(3)).max() < 1e-10
    assert abs(tree[0, :, 1] @ rot + t - tree[1, :, 1]).max() < 1e-10
    assert abs(leaves[0] @ rot + t - leaves[1]).max() < 1e-10
    raw = tree[0, :, 0] @ rot + t - tree[1, :, 0]
    return transform, np.linalg.norm(raw, axis=-1).max()


def clock():
    # Independent calibration on each active pair. Pool launches uniformly
    # over the seven possible holders before choosing the signal launch.
    # Unitarity on the one-mark subspace keeps these weights uniform.
    test = visit_clock.simultaneous([5 / 7, 1 / 7, 1 / 7], 0.5)
    rho, residual, _ = visit_clock.infer(test)
    fit = visit_clock.fit(rho)
    assert residual < 1e-12 and fit["departure"] < 1e-12
    assert abs(fit["gap_from_sector_averages"] - log(3)) < 1e-12
    return pi / (2 * log(3))


def run():
    rec = json.loads(pulse_source.FILE.read_bytes())
    chart = reply_chart.board()
    src, d = aligned.read()
    board = aligned.patch(d)
    pool = rp.pool(chart)
    assert (
        rec["manifest_sha256"]
        == src["manifest_sha256"]
        == chart.meta["manifest_sha256"]
    )
    assert rec["chart_sha256"] == digest(reply_chart.META)
    assert rec["grid"] == rp.GRID and rec["writes"] == rp.DURATION
    assert np.array_equal(board[0], chart.names[pool])
    atlas = np.rint(rp.GRID * rp.lookup(chart, pool, rp.RELAYS)).astype(int)
    outputs = [
        local_results(bank, atlas[:, k], src, board, k)
        for k, bank in enumerate(rec["banks"])
    ]
    trees, leaves, sites, units, stats = zip(*outputs, strict=True)
    assert sites[0] == sites[1]
    assert check_positions(sites[0]) == rec["manifest_sha256"]
    assert np.array_equal(units[0], units[1])
    # Open the source predictions only after both receivers have reported.
    expected = pulse_source.probabilities(chart)
    den = 2 ** np.arange(len(expected))
    assert np.array_equal(units[0][:-1] / den[:, None], expected[:, 0])
    assert np.array_equal(units[0][-1] / 32, expected[5, 1])
    u, v = np.array(trees), np.array(leaves)
    trans, residual = frame(u, v)
    p = u[0, :-1, 1]
    raw = np.linalg.det(u[:, [2, 5, 6], 0] - u[:, 1:2, 0])
    vol = np.linalg.det(p[[2, 5, 6]] - p[1])
    assert abs(vol - 91 / 768) < 1e-10
    assert np.allclose(p[2, :2], p[1, :2]) and abs(p[2, 2] - 2 * p[1, 2]) < 1e-11
    assert np.allclose(v[0, [1, 0], 2, 2] ** 2, [79, 75])
    tick = clock()
    changes = np.diff(p, axis=0) / tick
    assert (
        np.max(abs(changes @ trans[:3] - np.diff(u[1, :-1, 1], axis=0) / tick)) < 1e-10
    )
    return {
        "manifest_sha256": rec["manifest_sha256"],
        "receiver_file_sha256": digest(pulse_source.FILE),
        "receivers": stats,
        "path": list(rp.NAMES),
        "priority": pulse_source.registered_tree(chart)[1],
        "grid_numerators_with_monitored_control_last": units[0].tolist(),
        "path_stops_b": p.round(10).tolist(),
        "active_interval": round(tick, 10),
        "apparent_velocities_b": changes.round(10).tolist(),
        "raw_determinants": raw.round(10).tolist(),
        "determinant": "91/768",
        "frame": trans.round(10).tolist(),
        "max_raw_frame_difference_b": round(float(residual), 10),
        "held_out_stops": v.shape[1] * v.shape[2],
        "twin_squares": (v[0, [1, 0], :, 2] ** 2).round(9).tolist(),
        "probability_rounding_risk": 2
        * 8
        * 7
        * 2
        * exp(-2 * pulse_source.SAMPLES / (128**2)),
        "missing_leaf_risk": 2
        * 61
        * (4 * (0.75**pulse_source.COPIES) + 4 * (0.5**pulse_source.COPIES)),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
