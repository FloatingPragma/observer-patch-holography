"""Infer a metric from unlabeled directions using opposite squared ranges."""

import json

import numpy as np

from . import aligned, depth, destinations, ends, fringes

# Each pair uses both senses of one bearing. Give each receiver a
# different orientation and order. Choose an extra diagonal on each.
BASE = [(0, 6), (4, 2), (1, 8), (7, 11), (5, 10), (3, 9)]
EXTRA = [(8051, 5664), (13964, 10723)]
STATIONS = [0, 2388, 1631, 977]


def columns(a):
    x, y, z = a.T
    return np.column_stack([x * x, y * y, z * z, 2 * x * y, 2 * x * z, 2 * y * z])


def metric(data, base):
    # No address, bearing, angle or target position is given to the fit.
    # Every event is centred on the first common report.
    z = data - data[:, :1]
    u = z[:, base[1:]]
    coeff = np.linalg.lstsq(u, z, rcond=None)[0]
    assert np.linalg.matrix_rank(z, tol=1e-8) == 3
    assert abs(u @ coeff - z).max() < 1e-9
    assert np.linalg.matrix_rank(columns(u[:-1]), tol=1e-8) == 5
    eq = columns(u)
    q, _, r, s = np.linalg.lstsq(eq, np.ones(len(u)), rcond=None)
    assert r == 6 and abs(eq @ q - 1).max() < 1e-10
    a, b, c, d, e, f = q
    root = np.linalg.cholesky([[a, d, e], [d, b, f], [e, f, c]])
    directions = u @ root
    positions = np.linalg.solve(root, coeff).T
    assert abs(directions @ positions.T - z).max() < 1e-9
    return positions, float(s[-1])


def trial():
    src, board, rec, beams, even = fringes.read()
    a, b = ends.calibration()[:2]
    cal = [(src["receiver_offset"], a, False), (depth.SECOND, b, True)]
    refs = np.searchsorted(even, STATIONS)
    assert np.array_equal(even[refs], STATIONS)
    estimates = []
    for bank, (origin, axes, reverse) in enumerate(cal):
        chart = destinations.chart(board, origin, axes, reverse)
        sites = rec["local"]["traces"][bank]["identified"]
        ix = np.searchsorted(board[0], sites)
        assert np.array_equal(board[0][ix], sites)
        pairs = chart[ix]
        menu = beams["runs"][bank]["checks"][0]["settings"]
        chosen = [(menu[i], menu[j]) for i, j in BASE]
        if bank:
            chosen = [(v, u) for u, v in chosen[::-1]]
        settings = chosen + [EXTRA[bank]]
        raw = []
        for hi, lo in settings:
            pos, neg = pairs[np.searchsorted(even, [hi, lo])]
            span = np.sqrt(((pos - neg) ** 2).sum(axis=1).mean())

            def squared(q, pairs=pairs):
                return ((pairs - q) ** 2).sum(axis=2).mean(axis=1)

            raw.append((squared(neg) - squared(pos)) / (2 * span))
        estimate, margin = metric(np.array(raw), refs)
        estimates.append((estimate, margin))
    x, y = [e[0] for e in estimates]
    change = np.linalg.solve(x[refs[1:]], y[refs[1:]])
    assert abs(change @ change.T - np.eye(3)).max() < 1e-10
    residual = np.linalg.norm(x @ change - y, axis=1)
    assert residual.max() < 1e-9
    # Only at the check compare with the earlier four-range estimate.
    _, units, _, _, _ = fringes.locate(src, board, rec, even)
    actual = units * [np.sqrt(3) * aligned.B, aligned.B, aligned.B]
    error = np.linalg.norm(x - actual, axis=1)
    assert error.max() < 1e-9
    return {
        "manifest_sha256": src["manifest_sha256"],
        "input_sha256": fringes.PIN,
        "stations": STATIONS,
        "pairs": [list(pair) for pair in EXTRA],
        "held_out": len(x) - len(refs),
        "projection_rank": 3,
        "metric_ranks": [5, 6],
        "least_singular_values": [q for _, q in estimates],
        "max_frame_error": float(residual.max()),
        "max_previous_error": float(error.max()),
    }


if __name__ == "__main__":
    print(json.dumps(trial(), indent=2))
