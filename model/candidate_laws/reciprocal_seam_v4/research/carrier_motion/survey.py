"""Reconstruct each observer's ruler from the saved terminal probabilities."""

import json
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TOL = 1e-6


def read():
    return json.loads((HERE / "flight.json").read_bytes())


def sign(record, p):
    total = record["arrival"]
    return (record["plus"][p] - record["minus"][p]) / total


def frame(data, observer):
    bank = data["origins"][str(observer)]
    axes = bank["axes"]
    pilot = bank["stations"][str(observer)]["axes"]
    cal = np.array([[sign(m, p) for p in axes] for m in pilot])
    assert np.allclose(cal, cal.T)
    basis = np.linalg.cholesky((cal + cal.T) / 2)
    if observer == 153:
        basis = basis[:, [2, 0, 1]]
    return basis, cal


def exchange(data, source, receiver):
    # No coordinates, location survey or port pairing enter the exchange.
    sent = data["origins"][str(source)]["stations"][str(receiver)]["axes"]
    questions = data["origins"][str(receiver)]["axes"]
    raw = np.array([[sign(m, p) for p in questions] for m in sent])
    a, _ = frame(data, source)
    b, _ = frame(data, receiver)
    return np.linalg.solve(a, raw) @ np.linalg.inv(b.T)


def recover(data, observer):
    g = data["guide"]
    stations = data["origins"][str(observer)]["stations"]
    basis, cal = frame(data, observer)

    def response(i, p):
        return np.array([sign(m, p) for m in stations[str(i)]["axes"]])

    raw = np.array(
        [
            (response(x, p) - response(y, q)) / 2
            for x, y, (p, q) in zip(
                g["names"][:-1], g["names"][1:], g["mouths"], strict=True
            )
        ]
    )
    steps = np.linalg.solve(basis, raw.T).T
    positions = np.vstack([np.zeros(3), np.cumsum(steps, axis=0)])
    positions -= positions[g["names"].index(observer)]
    return positions, steps, raw, cal


def ranges(x):
    return np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)


def normal_response(data):
    a = data["origins"]["152"]["stations"]
    g = data["guide"]
    return [
        (sign(a[str(x)]["normal"], p) - sign(a[str(y)]["normal"], q)) / 2
        for x, y, (p, q) in zip(
            g["names"][:-1], g["names"][1:], g["mouths"], strict=True
        )
    ]


def clocks(data):
    # A launch copies the terminal clock labels. Every observer writes on
    # every visit, including waits. Earlier terminal copies are independent.
    g = data["guide"]
    out = {}
    for name, bank in data["origins"].items():
        nodes = g["names"]
        times = [bank["stations"][str(j)]["first"] for j in nodes]
        launch = nodes.index(int(name))
        prob = np.array(bank["terminal_probability"])
        volts = np.array(bank["electric"])
        out[name] = {
            "first": times,
            "reversed_priority": bank["reverse_order_first"],
            "first_probabilities": [float(prob[t, j]) for j, t in enumerate(times)],
            "centroid_positions": prob,
            "signed_transfers": volts[0] - volts,
            "start": launch,
        }
    return out


def bounds(raw, cal, bank):
    # Each raw joint probability and arrival is uncertain by TOL.
    # Entries of the three-by-three tables suffer at most 3e/(p-e).
    low = min(a["arrival"] for v in bank["stations"].values() for a in v["axes"])
    err = 3 * TOL / (low - TOL)
    delta_b = 3 * err
    delta_g = 9 * TOL / (1 - TOL)
    gamma = np.linalg.eigvalsh(cal)[0]
    # Triangle inequality on all differences of up to four steps.
    # Compare ||G^(-1/2) y|| with the perturbed norm using Loewner order.
    u = sqrt(3) * 4 * err / sqrt(gamma - delta_g)
    ratio = delta_g / gamma
    limit = (1 / sqrt(1 - ratio) - 1) * 4 + u
    return {
        "least_arrival": low,
        "signed_error": err,
        "reduced_axis_eigenvalue": gamma - delta_g,
        "third_singular_lower": np.linalg.svd(raw[:3], compute_uv=False)[-1] - delta_b,
        "range_error": limit,
    }


def alignment_bound(cal_a, cal_b, minimum):
    """In symmetric square-root frames. Fixed orthogonal conventions
    can be applied after the comparison without changing the errors."""
    dg = 9 * TOL / (1 - TOL)
    ds = 3 * TOL / (minimum - TOL)

    def perturb(c):
        least, _, greatest = np.linalg.eigvalsh(c)
        l = sqrt(least - dg)
        change = dg / (sqrt(least) + l)
        return l, sqrt(greatest), change, (sqrt(3) * ds + change) / l

    la, ha, sa, ea = perturb(cal_a)
    lb, hb, sb, eb = perturb(cal_b)
    rotation = (3 * ds + sa * hb + (ha + sa) * sb) / (la * lb)
    return {
        "orthogonal_map_change": rotation,
        "step_coordinate_change_A": ea,
        "step_coordinate_change_B": eb,
        "per_step_cross_check": ea + eb + rotation * (1 + ea),
        "from_common_address": 4 * (ea + eb + rotation * (1 + ea)),
    }


def report():
    data = read()
    a, da, ra, ga = recover(data, 152)
    b, db, rb, gb = recover(data, 153)
    # Compare the first four matched positions with a separate
    # colour exchange between the two terminal stations.
    fitted = np.linalg.solve(da[:3], db[:3])
    r = exchange(data, 152, 153)
    reverse = exchange(data, 153, 152)
    np.testing.assert_allclose(fitted, r, atol=1e-11, rtol=0)
    np.testing.assert_allclose(reverse, r.T, atol=1e-11, rtol=0)
    shift = b[0] - a[0] @ r
    assert np.max(abs(r @ r.T - np.eye(3))) < 2e-11
    forecast = b[3] - db[0]
    # The first and last port pairs are reversals. This prediction is
    # tested on the independent fifth terminal comparison.
    assert np.linalg.norm(forecast - b[4]) < 1e-11
    d = ranges(a)
    names = data["guide"]["names"]
    short = [
        (names[i], names[j]) for i, j in combinations(range(5), 2) if d[i, j] <= 1.001
    ]
    times = clocks(data)
    late = {}
    for key, bank in times.items():
        # End A uses only signed electric changes. End B uses only
        # receiver hit frequencies for the same preparation and stop.
        xa = a[bank["start"]] + bank["signed_transfers"] @ da
        xb = bank["centroid_positions"] @ b
        err = xa @ r + shift - xb
        cov = []
        for moment in [7, 10, 13, 17, 29]:
            centred = b - xb[moment]
            cov.append(
                np.linalg.eigvalsh(
                    centred.T @ np.diag(bank["centroid_positions"][moment]) @ centred
                ).tolist()
            )
        late[key] = {
            "max_position_error": float(np.max(np.linalg.norm(err, axis=1))),
            "max_velocity_error": float(
                np.max(np.linalg.norm(np.diff(err, axis=0), axis=1))
            ),
            "terminal_centroids_A": xa.round(12).tolist(),
            "spread_eigenvalues_at_7_10_13_17_29": cov,
        }
    sv = normal_response(data)
    volume = abs(np.linalg.det(da[:3]))
    altitude = volume / np.linalg.norm(np.cross(da[0], da[1]))
    panels = {}
    for who, pos, raw, cal in [(152, a, ra, ga), (153, b, rb, gb)]:
        bank = data["origins"][str(who)]
        panels[str(who)] = {
            "positions": pos.round(12).tolist(),
            "observed": raw.round(12).tolist(),
            "pilot_gram": cal.round(12).tolist(),
            "errors": bounds(raw, cal, bank),
        }
    return {
        "panels": panels,
        "alignment_bounds": alignment_bound(
            ga, gb, min(row["errors"]["least_arrival"] for row in panels.values())
        ),
        "directions_152": (da / np.linalg.norm(da, axis=1)[:, None]).round(12).tolist(),
        "velocity_at_crossing_152": da.round(12).tolist(),
        "mean_velocity_per_leg_152": (da / np.array([4, 3, 3, 3])[:, None])
        .round(12)
        .tolist(),
        "step_gram": (da @ da.T).round(12).tolist(),
        "step_gram_determinant": float(volume**2),
        "distances": d.round(12).tolist(),
        "possible_links": short,
        "frame_vs_exchange": float(np.linalg.norm(fitted - r, ord=2)),
        "round_trip_frame_error": float(np.linalg.norm(r @ reverse - np.eye(3), ord=2)),
        "rotation_A_to_B": r.round(12).tolist(),
        "translation_A_to_B": shift.round(12).tolist(),
        "map_max_error": float(np.max(abs(a @ r + shift - b))),
        "fifth_error": float(np.linalg.norm(forecast - b[4])),
        "normal_prediction_abs": float(altitude),
        "normal_read": sv,
        "per_rate_error": TOL,
        "terminal": late,
        "timing": {
            key: {
                name: v
                for name, v in row.items()
                if name in ("first", "reversed_priority", "first_probabilities")
            }
            for key, row in times.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
