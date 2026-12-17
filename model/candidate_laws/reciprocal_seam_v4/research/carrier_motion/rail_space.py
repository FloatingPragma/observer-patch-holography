"""Read a shared frame, positions and velocities from the same surface modes."""

import json
from itertools import combinations, pairwise
from math import pi, sqrt

import numpy as np

from .rail_motion import read, secant
from .rail_transfer import EPS, SITES, predict, unpack
from .registration import HERE, digest

C = 1 / sqrt(5)
U = sqrt((1 + C) / 2)
BOX = 10
TOL = 1e-8


def angular(row, unit):
    # The decoder uses no table of sites, graph, port keys or proposed distances.
    table = np.array(row["calibration"]) / unit
    m = table[:, 1:6] + 1j * table[:, 6:]
    plus = m[:, 1:3] + 1j * m[:, 3:]
    minus = m[:, 1:3] - 1j * m[:, 3:]
    assert min(abs(plus).min(), abs(minus).min()) > 0.4
    assert np.arcsin(2 * sqrt(2) * EPS / 0.4) < TOL
    E = row["frequency_factor"] * 8 * pi / (7 * U)
    k = E / 4
    q = E * np.sqrt(1 - (np.arange(2, 4) / 4) ** 2)
    return k, q, np.angle(plus * minus.conj()), np.angle(plus[:, 1] * plus[:, 0].conj())


def reconstruct(row, unit, f, err, *, phase_radius=TOL):
    k, q, zphase, xphase = angular(row, unit)
    rz = phase_radius / q[0]
    rx = (2 * phase_radius + abs(q[1] - q[0]) * rz) / k
    ry = (err + U * rx + C * rz) * 2 / (1 - C)
    coords = []
    zmiss = []
    ymiss = []
    for (s, t), w, g in zip(zphase, xphase, f, strict=True):
        # Include all windings intersecting the declared box.
        bound = int(np.ceil(q[0] * (BOX + rz) / pi + 0.5))
        candidates = []
        for j in range(-bound, bound + 1):
            z = (s + 2 * pi * j) / (2 * q[0])
            if abs(z) > BOX + rz:
                continue
            loss = abs(np.angle(np.exp(1j * (2 * q[1] * z - t))))
            if loss > 2 * phase_radius + 2 * q[1] * rz:
                zmiss.append(loss)
            else:
                candidates.append(z)
        if len(candidates) != 1:
            raise ValueError("Unresolved vertical phase")
        z = candidates[0]
        theta = np.angle(np.exp(1j * (w - (q[1] - q[0]) * z)))
        bound = int(np.ceil(k * (BOX + rx) / (2 * pi) + 0.5))
        accepted = []
        for j in range(-bound, bound + 1):
            x = (theta + 2 * pi * j) / k
            if abs(x) > BOX + rx:
                continue
            y = 2 * (g - U * x - C * z) / (1 - C)
            if abs(y) > BOX + ry:
                ymiss.append(abs(y) - BOX)
            else:
                accepted.append((x, y, z))
        if len(accepted) != 1:
            raise ValueError("Unresolved tangential phases")
        coords.append(accepted[0])
    radius = float(np.linalg.norm([rx, ry, rz]))
    X = np.array(coords)
    assert np.linalg.norm(X[0]) < radius
    X[0] = 0
    return X, {
        "radius": radius,
        "errors": [float(x) for x in [rx, ry, rz]],
        "other_vertical_angle": float(min(zmiss)),
        "other_horizontal_excess": float(min(ymiss)),
    }


def distances(X):
    return np.linalg.norm(X[:, None] - X[None, :], axis=2)


def checks(X, r, dials, N, eps):
    # Hold back the other two trit projections and all paired-sign ranges.
    direct = 10 * (2 * np.array(dials["single"])[:, 1:] / N - 1)
    x, y, z = X.T
    answer = np.column_stack([U * x - (1 - C) * y / 2 - C * z, z])
    assert abs(direct - answer).max() < 10 * eps + r
    i, j = np.triu_indices(11, 1)
    d = distances(X)[i, j]
    d2 = 300 * (2 * np.array(dials["ranges"]) / N - 1)
    allowance = 300 * eps + 4 * r * (d + r)
    assert np.all(abs(d * d - d2) < allowance)
    # Perturb the three anchor vectors separately using the exact G origin.
    singular = np.linalg.svd(X[[1, 2, 7]], compute_uv=False)[-1] - sqrt(3) * r
    assert singular > 0
    return {
        "held_direction_max": float(abs(direct - answer).max()),
        "squared_distance_max": float(abs(d * d - d2).max()),
        "worst_fraction": float(np.max(abs(d * d - d2) / allowance)),
        "anchor_lower": float(singular),
        "volume": float(abs(np.linalg.det(X[[1, 2, 7]])) / 6),
    }


def motion(X, r, transfer):
    T = unpack(transfer["operator"])
    step = transfer["clock"]["step"]
    dt = (step[0] + step[1]) / 2
    de = (step[1] - step[0]) / 2
    E = transfer["operator_error"]
    d = distances(X).max()
    # In each projected direction the range is bounded by the diameter.
    ps = np.array([abs(predict(T, n)) ** 2 for n in range(11)])
    means = ps @ X
    mr = r + np.arange(11) * d * E
    rates = []
    for x, y, rx, ry in zip(means[:-1], means[1:], mr[:-1], mr[1:], strict=True):
        rates.append(secant(x, y, [0, 0], step, (rx + ry) / 2))
    low = np.linalg.svd(means[1:], compute_uv=False)[-1] - np.linalg.norm(mr[1:])
    assert low > 0
    # An origin with a calibrated zero needs no position allowance.
    speed = np.linalg.norm(np.diff(means, axis=0), axis=1) / dt
    erate = (mr[1:] + mr[:-1] + speed * de) / step[0]
    return {
        "means": means.tolist(),
        "mean_error": mr.tolist(),
        "singular_lower": float(low),
        "velocity": (np.diff(means, axis=0) / dt).tolist(),
        "velocity_radius": erate.tolist(),
        "step": step,
        "secants": rates,
        "minimum_speed": min(s["speed"][0] for s in rates),
    }


def align(A, B, ra, rb, anchors=(1, 2, 7)):
    # Both origins are G. Use only the three chosen anchors to register directions.
    i = list(anchors)
    L, _, R = np.linalg.svd(A[i].T @ B[i])
    W = L @ R
    # If W0 is the exact orthogonal alignment, its fitting residual
    # is at most sqrt(3)*(ra+rb). The optimum does at least as well.
    angle = 2 * sqrt(3) * (ra + rb) / np.linalg.svd(A[i], compute_uv=False)[-1]
    miss = np.linalg.norm(A @ W - B, axis=1)
    assert np.all(miss <= ra + rb + angle * np.linalg.norm(A, axis=1))
    return W, float(angle), float(max(miss))


def compare(left, right):
    X, Y = np.array(left["sites"]), np.array(right["sites"])
    a, b = left["motion"], right["motion"]
    W, err, held = align(X, Y, left["radius"], right["radius"])
    velocity = np.array(a["velocity"])
    m = np.linalg.norm(velocity @ W - b["velocity"], axis=1)
    allowed = (
        np.array(a["velocity_radius"])
        + b["velocity_radius"]
        + np.linalg.norm(velocity, axis=1) * err
    )
    assert np.all(m <= allowed)
    for i, j in zip(a["secants"], b["secants"], strict=True):
        assert max(i["speed"][0], j["speed"][0]) <= min(i["speed"][1], j["speed"][1])
    return {
        "orthogonal": W.tolist(),
        "operator_error": err,
        "site_mismatch": held,
        "rate_mismatch": float(m.max()),
        "worst_fraction": float(max(m / allowed)),
    }


def alphabet():
    # The twelve trit directions, without the names of their contact slots.
    R = []
    for sign in (-1, 1):
        for s in (-1, 1):
            R.extend(
                [
                    (s * U, sign * (1 - C) / 2, sign * C),
                    (s * sqrt((1 - C) / 2), -sign * (1 + C) / 2, sign * C),
                ]
            )
        R.extend([(0, 2 * sign * C, sign * C), (0, 0, sign)])
    return np.asarray(R)


def tree(T, error, origin):
    # One visit to each edge. A longer simple path cannot be increasing
    # in time in both directions. Positive lower bounds certify all edges.
    weights = np.minimum(abs(T), abs(T.T))
    edges = [(i, j) for i, j in combinations(range(len(T)), 2) if weights[i, j] > error]
    if len(edges) != len(T) - 1:
        raise ValueError("The mutually reachable pairs do not certify the tree")
    seen = {origin}
    paths = []
    while len(seen) < len(T):
        cross = [
            (i, j) if i in seen else (j, i)
            for i, j in edges
            if (i in seen) != (j in seen)
        ]
        if not cross:
            raise ValueError("Disconnected graph")
        for i, j in cross:
            paths.append((i, j))
            if j in seen:
                raise ValueError("Cycle")
            seen.add(j)
    return paths, float(min(weights[i, j] for i, j in paths) - error)


def decode_sites(row, unit, T, error, origin=0, frequency=None):
    # No bare contact read, site coordinate, direction assignment, route
    # or contact order enters this inverse.
    edges, margin = tree(T, error, origin)
    table = np.asarray(row["calibration"]) / unit
    modes = table[:, 1:6] + 1j * table[:, 6:]
    F = modes[:, 1] + 1j * modes[:, 3]
    if min(abs(F)) <= 0.4:
        raise ValueError("Phase not resolved")
    ph = F / abs(F)
    if frequency is None:
        frequency = row["frequency_factor"]
    E = frequency * 8 * pi / (7 * U)
    R = alphabet()
    wave = np.exp(1j * E * (R[:, 0] / 2 + sqrt(0.75) * R[:, 2]))
    sep = float((abs(wave[:, None] - wave) + 3 * np.eye(len(R))).min())
    if sep <= 4 * TOL:
        raise ValueError("Two trit directions have indistinguishable phases")
    X = np.zeros((len(T), 3))
    distances_ = []
    for i, j in edges:
        err = abs(wave - ph[j] * ph[i].conjugate())
        if min(err) > 2 * TOL:
            raise ValueError("No matching contact phase")
        distances_.append(min(err))
        X[j] = X[i] + R[err.argmin()]
    return X, {
        "contacts": [list(p) for p in edges],
        "mutual_floor": margin,
        "code_separation": sep,
        "max_phase_miss": float(max(distances_)),
    }


def held_pilots(X, dials, N, eps):
    x, y, z = X.T
    signs = 10 * (2 * np.array(dials["single"]) / N - 1)
    xyz = np.column_stack(
        [U * x + (1 - C) * y / 2 + C * z, U * x - (1 - C) * y / 2 - C * z, z]
    )
    delta = float(abs(xyz - signs).max())
    assert delta < 10 * eps
    verification = checks(X, 0, dials, N, eps)
    verification.update(all_bearing_error=delta)
    return verification


def word_predictions(X, step):
    word = "GBAJ"
    path = [X[SITES.index(s)] for s in word]
    return [secant(a, b, [0, 0], step) for a, b in pairwise(path)]


def overlap(first, second):
    for key in ("duration", "velocity", "speed"):
        x, y = np.asarray(first[key]), np.asarray(second[key])
        if not np.all(
            np.maximum(x[..., 0], y[..., 0]) <= np.minimum(x[..., 1], y[..., 1])
        ):
            raise ValueError(f"Independent {key} readings disagree")


def compare_terminal(record, held, paths):
    # Reset private origins at G, compare three nonzero matches, then
    # reserve all other positions and the distributions at all eleven stops.
    X = np.array(record["sites"])
    Y = np.array(held["positions"])
    shift = Y[0]
    W, _, resid = align(X, Y - shift, 1e-12, 1e-12)
    r = record["motion"]
    m = np.array(r["means"]) @ W + shift
    err = np.linalg.norm(m - held["means"], axis=1)
    assert np.all(err <= np.array(r["mean_error"]) + held["mean_radius"] + 1e-11)
    for i, s in enumerate(held["secants"]):
        v = secant(
            m[i], m[i + 1], [0, 0], r["step"], max(r["mean_error"][i : i + 2]) + 1e-11
        )
        overlap(v, s)
    # Compare the predicted locations and intervals with the independent
    # angular packets. The packet directions were calibrated in the tilted frame.
    missing = 0
    worst = 0.0
    steps = 0
    for points, word in zip(paths["events"], paths["route_check"], strict=True):
        pts = X[[SITES.index(c) for c in word]]
        obs = np.array(points)
        diff = np.linalg.norm(pts - obs[:, 1:], axis=1)
        missing += int((diff > paths["space_radius"]).any())
        worst = max(worst, float(max(diff)))
        for j in range(3):
            pred = secant(pts[j], pts[j + 1], [0, 0], r["step"], 1e-12)
            t = paths["time_radius"]
            a, b = obs[j : j + 2, 0]
            measured = secant(
                obs[j, 1:],
                obs[j + 1, 1:],
                [a - t, a + t],
                [b - t, b + t],
                paths["space_radius"],
            )
            overlap(pred, measured)
            steps += 1
    assert not missing
    return {
        "to_terminal_frame": W.tolist(),
        "translation": shift.tolist(),
        "site_mismatch": resid,
        "mean_mismatch": float(err.max()),
        "unmarked_velocity_checks": len(held["secants"]),
        "marked_velocity_checks": steps,
        "packet_position_mismatch": worst,
    }


def make():
    transfer = read("rail_transfer")
    dial = read("rail_dials")
    raw = read("rail_interference")
    modes = read("rail_modes")
    assert dial["guide"] == raw["guide"] == transfer["source"]["guide"]
    assert raw["signals_sha256"] == dial["signals_sha256"]
    assert transfer["inputs"]["rail_interference.json"] == digest(
        HERE / "rail_interference.json"
    )
    assert modes["inputs"]["rail_dials.json"] == digest(HERE / "rail_dials.json")
    N = dial["shots"]
    eps = modes["raw_error"]
    timed = {}
    for h, row in raw["panels"].items():
        d = transfer["panels"][h]
        X, info = decode_sites(
            row, raw["unit"], unpack(d["operator"]), d["operator_error"]
        )
        timed[h] = {
            "sites": X.tolist(),
            "radius": 1e-12,
            **info,
            "motion": motion(X, 1e-12, d),
            "GBAJ": word_predictions(X, d["clock"]["step"]),
        }
    agreement = compare(timed["P"], timed["Q"])
    # Check the unsealed independent bearings and ranges only after decoding.
    out = {}
    for h, row in raw["panels"].items():
        data = dial["panels"][row["orientation"]][h[0]]
        measured = np.array(timed[h]["sites"])
        timed[h]["held"] = held_pilots(measured, data, N, eps)
        f = 10 * (2 * np.array(data["single"])[:, 0] / N - 1)
        X, info = reconstruct(row, raw["unit"], f, 10 * eps)
        r = info["radius"]
        assert np.linalg.norm(X - measured, axis=1).max() <= r
        out[h] = {
            "sites": X.tolist(),
            **info,
            "check": checks(X, r, data, N, eps),
            "motion": motion(X, r, transfer["panels"][h]),
        }
    original = read("rail_motion")
    paths = read("rail_history")
    for name in ("rail_motion", "rail_history"):
        assert digest(HERE / (name + ".json")) == transfer["inputs"][name + ".json"]
    for h in ("P", "Q"):
        timed[h]["terminal_check"] = compare_terminal(
            timed[h], original["panels"][h], paths["panels"][h]
        )
    P, Q, alt = [out[h] for h in ("P", "Q", "Q_classes")]
    comparison = compare(P, Q)
    # A change of angular registration preserves the gate. Ask which
    # distances remain unchanged across the two reconstructions.
    d = abs(distances(np.array(Q["sites"])) - distances(np.array(alt["sites"])))
    fail = [
        SITES[i] + SITES[j]
        for i, j in combinations(range(11), 2)
        if d[i, j] > 2 * (Q["radius"] + alt["radius"])
    ]
    assert fail == ["JK", "JL", "KF", "LF"]
    return {
        "scope": "2a and 2b. Five paired surface coefficients, trit alphabet and one tree visit. The continuous check replaces the alphabet by one extra scalar. Material units and G modular convention. No proper range inferred.",
        "source": transfer["source"],
        "inputs": {
            s + ".json": digest(HERE / (s + ".json"))
            for s in (
                "rail_interference",
                "rail_transfer",
                "rail_dials",
                "rail_modes",
                "rail_motion",
                "rail_history",
            )
        },
        "panels": timed,
        "agreement": agreement,
        "continuous": {"panels": out, "agreement": comparison},
        "changed_ranges": fail,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
