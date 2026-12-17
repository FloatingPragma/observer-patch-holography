"""Reconstruct both frames and the motion from scalar detector counts alone.

No transition table, port directions, neutral launch, slot fluxes, held
position answers or chronology enter the reader. The measured clock
supplies a date for each private tag and its calibration interval.
"""

import itertools
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from flint import arb, ctx

HERE = Path(__file__).parent
INSTRUMENT = HERE / "cell_probe.json"
CLOCK = HERE / "cell_clock.json"
RISK = 0.001
# Include nominal numerical detector probability allowance separately.
NUMERICAL = 1e-10


def signed(k, n):
    a = np.asarray(k)
    if not np.issubdtype(a.dtype, np.integer) or a.min() < 0 or a.max() > n:
        raise ValueError("Invalid binary comparison")
    return 2 * a / n - 1


def errors(record):
    def eps(n):
        return sqrt(2 * log(2 * 256 / RISK) / n) + NUMERICAL

    mult = 3 * record["degree"] ** 2 / 128
    return mult * eps(record["range_trials"]), eps(record["amplitude_trials"])


def recover(x, ix):
    """Anchor distances only, with one origin and three local axes."""
    j, *rest = ix
    triad = x[np.ix_(ix, ix)]
    gram = (triad[0, :, None] + triad[0, None, :] - triad) / 2
    # This matrix uses only pairs touching one of the four references.
    g = (x[j, None, :] + x[rest, j, None] - x[rest]) / 2
    frame = np.linalg.cholesky(gram[1:, 1:])
    return np.linalg.solve(frame, g).T, gram[1:, 1:]


def enclosure(x, ix, epsilon):
    """Interval Cholesky on the independent readings for one frame."""
    with ctx.workprec(100):
        d = [
            [arb(0) if i == j else arb(x[i, j], epsilon) for j in range(7)]
            for i in range(7)
        ]
        h, a, b, c = ix
        p, q, r = [d[h][i] for i in (a, b, c)]
        u = p.sqrt()
        v = (p + q - d[a][b]) / (2 * u)
        w = (q - v * v).sqrt()
        y = (p + r - d[a][c]) / (2 * u)
        z = ((q + r - d[b][c]) / 2 - y * v) / w
        last = (r - y * y - z * z).sqrt()
        assert u > 0 and w > 0 and last > 0
        out = []
        for i in range(7):
            if i in ix:
                zero = arb(0)
                row = [[zero] * 3, [u, zero, zero], [v, w, zero], [y, z, last]][
                    ix.index(i)
                ]
            else:
                t = d[h][i]
                X = (p + t - d[a][i]) / (2 * u)
                Y = ((q + t - d[b][i]) / 2 - X * v) / w
                Z = ((r + t - d[c][i]) / 2 - X * y - Y * z) / last
                row = [X, Y, Z]
            out.append(row)
        return out


def ranges(panel, record):
    scale = 3 * record["degree"] ** 2 / 128

    def convert(counts):
        return signed(counts, record["range_trials"]) * scale

    e, _ = errors(record)
    d = np.zeros((7, 7))
    for (a, b), x in zip(record["pairs"], convert(panel["range_counts"]), strict=True):
        d[a, b] = d[b, a] = x
    ix = panel["anchors"]
    points, g = recover(d, ix)
    margin = float(np.linalg.eigvalsh(g)[0] - 4.5 * e)
    if margin <= 0:
        raise ValueError("The three directions are unresolved")
    boxes = enclosure(d, ix, e)
    radius = np.array(
        [
            [float(abs(y - v).upper()) + 1e-12 for y, v in zip(r, x, strict=True)]
            for r, x in zip(boxes, points, strict=True)
        ]
    )
    held = []
    for i, j in record["pairs"]:
        if i not in ix and j not in ix:
            pred = sum((x - y) ** 2 for x, y in zip(boxes[i], boxes[j], strict=True))
            low, high = float(pred.lower()) - 1e-12, float(pred.upper()) + 1e-12
            if not low - e <= d[i, j] <= high + e:
                raise ValueError("Independent range fails frame prediction")
            held.append(
                {
                    "pair": [i + 1, j + 1],
                    "forecast": [low, high],
                    "measured": float(d[i, j]),
                }
            )
    r = convert(panel["first_writes"])
    # At the second write the candidate height coefficient is fixed
    # by the first two pooled squared ranges. Use all q in the box.
    q = arb(float(r[0]), e)
    square = (arb(float(r[1]), e) - q * (1 - q)) / (q * q)
    height = 1 - square / 3

    def endpoints(x):
        return [float(x.lower()) - 1e-11, float(x.upper()) + 1e-11]

    return (
        d,
        points,
        radius,
        {
            "min_gram_lower": margin,
            "point_error": float(radius.max()),
            "points": points.tolist(),
            "held": held,
            "first_three_ranges": r.tolist(),
            "squared_distance_72_from_two_returns": endpoints(square),
            "height_squared_if_triangular": endpoints(height),
        },
    )


def motion(panel, clock, record):
    D, X, radii, geometry = ranges(panel, record)
    er, es = errors(record)
    n = record["amplitude_trials"]
    A = np.vstack([np.ones(7), signed(panel["standards"], n)])
    sigma = float(np.linalg.svd(A, compute_uv=False)[-1])
    if sigma <= sqrt(42) * es:
        raise ValueError("Unresolved colour responses")
    eps = 2 * sqrt(6) * es / sigma + 1e-11
    tag = sorted(panel["unknown"], key=clock["dates"].__getitem__)
    days = [clock["dates"][i] for i in tag]
    if len(days) != 5 or any(j - i != 1 for i, j in itertools.pairwise(days)):
        raise ValueError("Missing or duplicated clock appointment")
    y = [signed(panel["unknown"][i]["pulses"], n) for i in tag]
    P = np.linalg.solve(A, np.column_stack([np.ones(5), y]).T).T
    assert min(P.ravel()) > eps
    time = np.array(clock["modular_per_visit"])
    dt = time.mean()
    pos = P @ X
    delta = np.diff(P, axis=0)
    v = np.diff(pos, axis=0) / dt
    radius = radii.max(0) + eps * np.linalg.norm(X, axis=0)
    speed_error = 2 * radius / time[0] + abs(v) * (dt - time[0]) / time[0]
    # Coordinate-free rank bound. Restrict to literal differences of
    # measurements on separate copies without a position intervention.
    B = -delta @ D @ delta.T / 2
    third = np.linalg.eigvalsh(B)[-3] - 7 * er * np.linalg.norm(delta, 2) ** 2 / 2
    centered_size = sqrt((D.sum() + 42 * er) / 14)
    if third <= 0:
        raise ValueError("Motion in three independent directions unresolved")
    lower = (sqrt(third) - 4 * eps * centered_size) / time[1]
    if lower <= 0:
        raise ValueError("Three-dimensional motion loses rank under errors")
    held = [panel["unknown"][i]["range"] for i in tag]
    observed = 3 * record["degree"] ** 2 / 128 * signed(held, record["range_trials"])
    forecast = P @ D[6]
    allowance = 2 * er + eps * np.linalg.norm(D[6])
    if np.max(abs(observed - forecast)) > allowance:
        raise ValueError("The pooled moving response disagrees with the forecast")
    return {
        "observer": panel["observer"],
        "survey": geometry,
        "tags": tag,
        "visits": days,
        "time_interval": time.tolist(),
        "duration_used": float(dt),
        "seven_by_seven_min_singular": sigma,
        "probability_l2_error": eps,
        "probabilities": P.tolist(),
        "positions": pos.tolist(),
        "position_error": radius.tolist(),
        "velocities": v.tolist(),
        "velocity_error": speed_error.tolist(),
        "third_velocity_singular_lower": float(lower),
        "msd_forecast": forecast.tolist(),
        "msd_measured": observed.tolist(),
        "msd_comparison_allowance": float(allowance),
    }


def match(panels):
    """Fix the Euclidean change of frame using the four shared names only."""
    a, b = panels
    X, Y = [np.array(x["survey"]["points"]) for x in panels]
    shared = [0, 1, 2, 6]
    x, y = X[shared], Y[shared]
    u, _, v = np.linalg.svd((x - x.mean(0)).T @ (y - y.mean(0)))
    Q = u @ v
    offset = y.mean(0) - x.mean(0) @ Q
    t = [p["time_interval"] for p in panels]
    joint = [max(i[0] for i in t), min(i[1] for i in t)]
    if joint[1] <= joint[0]:
        raise ValueError("No common modular interval")
    result = {
        "orthogonal": Q.tolist(),
        "offset": offset.tolist(),
        "shared": (np.array(shared) + 1).tolist(),
        "common_time": joint,
        "max_withheld_site_residual": float(
            np.max(abs((X @ Q + offset - Y)[[3, 4, 5]]))
        ),
    }
    for code in ("positions", "velocities"):
        dx = np.asarray(a[code]) @ Q - np.asarray(b[code])
        if code == "positions":
            dx += offset
        result[code + "_max_component_difference"] = float(np.max(abs(dx)))
    return result


def make():
    data = json.loads(INSTRUMENT.read_bytes())
    clock = json.loads(CLOCK.read_bytes())
    assert data["source"] == clock["source"]
    panels = []
    for row, t in zip(data["panels"], clock["receivers"], strict=True):
        assert row["observer"] == t["receiver"]
        dates = {key: t[key] for key in ("dates", "modular_per_visit")}
        comparison = {
            key: data[key]
            for key in ("range_trials", "amplitude_trials", "degree", "pairs")
        }
        panels.append(motion(row, dates, comparison))
    er, es = errors(data)
    return {
        "source": data["source"],
        "scope": "2a and 2b. Boundaries of the colour response instrument and the measured two-mode clock. Unknown motion from six terminal scalar averages per mark. All chronological tags supplied by the independent recovery on matched releases.",
        "range_error": er,
        "contrast_error": es,
        "panels": panels,
        "match": match(panels),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
