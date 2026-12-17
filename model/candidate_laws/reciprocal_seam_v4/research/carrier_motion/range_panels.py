"""Independent agreement of matched range differences, with no fitted positions."""

import json
from argparse import ArgumentParser
from itertools import combinations
from math import sqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from . import birth_track as pilot
from . import range_comparison as r

ECHO = r.ECHO
# Two complementary parity classes of the corners of the supplied station box.
LEFT = (0, 2, 5, 7)
RIGHT = (1, 3, 4, 6)
RADIO_DIGITS = 10**6
PILOT_DIGITS = 10**10


def projections(stations, squares):
    # Four affine-independent rows. An arbitrary stop-dependent intercept
    # drops out. Subtraction between columns also cancels all station offsets.
    centred = stations - stations.mean(axis=0)
    if np.linalg.svd(centred, compute_uv=False)[-1] < 1e-5:
        raise ValueError("Flat calibration")
    return -0.5 * squares @ np.linalg.pinv(centred).T


def minor_orders(H):
    a, b, c = (int(H[i, i]) for i in range(3))
    x, y, z = int(H[0, 1]), int(H[0, 2]), int(H[1, 2])
    return [
        a,
        a * b - x * x,
        a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x,
    ]


def score(x, y, digits):
    # Integer certification on the reported difference vectors at stated resolution.
    if x.shape != y.shape or x.ndim != 2 or x.shape[1] != 3 or len(x) < 3:
        raise ValueError("Three paired contrasts required")
    u = np.rint(x * digits).astype(np.int64).astype(object)
    v = np.rint(y * digits).astype(np.int64).astype(object)
    n = len(u)
    H = u.T @ v + v.T @ u
    E = u.T @ u + v.T @ v
    scale = 2 * digits * digits * n
    h = float(np.linalg.eigvalsh(np.asarray(H, float) / scale)[0])
    # Two-sided integer grid certificate by Sylvester's test.
    lower = int(np.floor(h * digits))
    I = np.eye(3, dtype=int).astype(object)

    def positive(k):
        return min(minor_orders(H - k * (scale // digits) * I)) > 0

    while not positive(lower):
        lower -= 1
    while positive(lower + 1):
        lower += 1
    # The normalized bound requires no choice of length units.
    rho = None
    if min(minor_orders(E)) > 0:
        low, high = -1000001, 1000000
        while high > low + 1:
            mid = (low + high) // 2
            if min(minor_orders(1000000 * H - mid * E)) > 0:
                low = mid
            else:
                high = mid
        rho = low / 1e6
    h0 = lower / digits
    a, b = [sqrt(float(np.trace(z.T @ z)) / (n * digits**2)) for z in (u, v)]
    stable = 2 * h0 / (sqrt((a + b) ** 2 + 4 * h0) + a + b) if h0 > 0 else 0.0
    return {
        "pairs": n,
        "lower": h0,
        "upper": (lower + 1) / digits,
        "relative_lower": rho,
        "each_vector_rms_budget": stable,
        "first_rms": a,
        "second_rms": b,
    }


def differences(x):
    i, j = np.triu_indices(len(x), 1)
    return x[i] - x[j]


def tetra(B, ranges):
    # d is a mean of squared reports, not a square of a mean.
    d = (ranges**2).mean(axis=0)
    centred = B - B.mean(axis=0)
    gram = centred.T @ centred
    assert np.array_equal(gram, np.diag(np.ptp(B, axis=0) ** 2))
    x = projections(B, d)
    # Redundant self-consistency equation, using the centroid as origin.
    mismatch = abs((x * x).sum(-1) + np.sum(centred**2) / 4 - d.mean(-1))
    # An illustrative simultaneous half-record-unit perturbation. For this
    # complementary box, each column coefficient has modulus 1/(4*side).
    vector_bound = (ranges.mean(axis=(0, -1)) + 0.25) * np.linalg.norm(
        1 / np.ptp(B, axis=0)
    )
    return x, mismatch, vector_bound


def panel_stats(left, right, chosen, shortest):
    x, y = left[0][1::2][chosen], right[0][1::2][chosen]
    X, Y = map(differences, (x, y))
    summary = score(X, Y, RADIO_DIGITS)
    n = len(x)
    budgets = [
        float(np.sqrt(2 * np.sum(u[2][1::2][chosen] ** 2) / (n - 1)))
        for u in (left, right)
    ]
    a, b = np.array(budgets) + 1e-6
    loss = b * summary["first_rms"] + a * summary["second_rms"] + a * b
    # Each station may also move by half a centimetre in Euclidean norm.
    # The perturbation of the centred four-row matrix is then <= 1 cm.
    gamma = 1 / shortest
    if gamma >= 1:
        combined = None
    else:
        X0, Y0 = summary["first_rms"], summary["second_rms"]
        A = (a + gamma * X0) / (1 - gamma)
        B = (b + gamma * Y0) / (1 - gamma)
        combined = float(summary["lower"] - A * Y0 - B * X0 - A * B)
    return {
        "sightings": n,
        "agreement": summary,
        "half_unit_change_bounds": budgets,
        "lower_with_half_unit_errors": float(summary["lower"] - loss),
        "lower_with_half_unit_range_and_station_errors": combined,
        "reversed_pairing": score(X, differences(y[::-1]), RADIO_DIGITS),
    }


def radio_panels(data, stations, swap):
    # Each side uses disjoint station rows AND disjoint channel groups.
    raw = data.astype(float).swapaxes(2, 3)
    left = tetra(stations[list(LEFT)], raw[swap::2, ..., LEFT])
    right = tetra(stations[list(RIGHT)], raw[1 - swap :: 2, ..., RIGHT])
    masks = []
    medians = []
    for q in (left, right):
        med = float(np.median(q[1][::2]))
        medians.append(med)
        masks.append(q[1][1::2] < med)
    valid = masks[0] & masks[1]
    out = {
        "left_channels": [2 + swap, 4 + swap],
        "right_channels": [3 - swap, 5 - swap],
        "odd_column_medians": medians,
    }
    keep = {"all": np.ones_like(valid, dtype=bool), "screened": valid}
    for key, mask in keep.items():
        out[key] = panel_stats(
            left, right, mask, float(np.min(np.ptp(stations, axis=0)))
        )
    return out, left[0], right[0], keep


def check_target(trial, reference):
    # Strictly for the separate reference comparison. No registration fit.
    out, x, y, keep = trial
    for key, mask in keep.items():
        t = differences(reference[1::2][mask])
        out[key]["scheduled_reference"] = {
            side: score(differences(v[1::2][mask]), t, RADIO_DIGITS)
            for side, v in zip(("left", "right"), (x, y), strict=True)
        }
    return out


def radio(archive):
    raw = r.load_radio(archive)
    out = {}
    with ZipFile(archive) as z:
        for i, name in enumerate(r.LAYOUT):
            B = r.raw(z, f"Environment{i // 2}/Anchors").astype(float).T
            D = raw[name]
            assert D.shape == (4, 30, 8, 7) and (D > 0).all() and (D < 65535).all()
            sets = [radio_panels(D, B, swap) for swap in (0, 1)]
            _, targets = r.target(z, name)
            out[name] = [check_target(trial, targets) for trial in sets]
    return out


def split(stations):
    # Only the eight non-target points are available to the selector.
    if stations.shape != (8, 3):
        raise ValueError("Eight labelled standards required")
    choices = []
    for one in combinations(range(8), 4):
        if one[0] != 0:
            continue
        two = tuple(j for j in range(8) if j not in one)
        margins = []
        for panel in (one, two):
            a = stations[list(panel)]
            margins.append(np.linalg.svd(a - a.mean(0), compute_uv=False)[-1])
        choices.append((round(float(min(margins)), 11), one, two))
    return max(choices)


def pair(stations, a, b, left, right):
    # Each panel sees its own four distances from each target. The
    # target-to-target distance and their two pilot coordinates stay hidden.
    remaining = np.array([j for j in range(10) if j not in (a, b)])
    margin, i, j = split(stations[remaining])
    sides = []
    for panel, D in ((i, left), (j, right)):
        p = remaining[list(panel)]
        sides.append(projections(stations[p], D[a, p] - D[b, p]))
    return np.array(sides), margin


def material(x, first, second):
    results = []
    margins = []
    for a, b in combinations(range(10), 2):
        y, q = pair(x, a, b, first, second)
        results.append(y)
        margins.append(q)
    u, v = np.stack(results, axis=1)
    truth = differences(x)
    return {
        "sightings": 10,
        "minimum_panel_singular": min(margins),
        "agreement": score(u, v, PILOT_DIGITS),
        "held_pilot": {
            "left": score(u, truth, PILOT_DIGITS),
            "right": score(v, truth, PILOT_DIGITS),
        },
        "largest_pilot_residual": float(
            max(np.linalg.norm(d - truth, axis=1).max() for d in (u, v))
        ),
        "largest_interpanel_residual": float(np.linalg.norm(u - v, axis=1).max()),
        "reversed_order": score(u, -v, PILOT_DIGITS),
    }


def replay():
    record = json.loads(ECHO.read_bytes())
    x = pilot.pilot_frame()
    out = {}
    for kind in ("squares", "without_internal_echoes"):
        a, b = [
            np.array(record["charts"][k][kind], float) / record["squared_range_digits"]
            for k in ("A", "E")
        ]
        out[kind] = {"A_then_E": material(x, a, b), "E_then_A": material(x, b, a)}
    return out


def report(archive):
    source = json.loads(ECHO.read_bytes())["source"]
    return {
        "radio_dataset": "Tang et al., 2025, CC BY 4.0 https://doi.org/10.6084/m9.figshare.28121846.v1",
        "archive_sha256": r.SHA,
        "station_rows_zero_based": [LEFT, RIGHT],
        "data_columns": 480 * 7,
        "source": source,
        "echo_sha256": r.digest(ECHO),
        "radio": radio(archive),
        "v4": replay(),
    }


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("archive", type=Path)
    print(json.dumps(report(p.parse_args().archive), indent=1, allow_nan=False))
