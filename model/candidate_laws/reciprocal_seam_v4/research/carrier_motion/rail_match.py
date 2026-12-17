"""Match anonymous surface preparations and date them by binary comparisons."""

import json
from itertools import combinations, pairwise
from math import log, sqrt

import numpy as np

from . import rail_modes as modes
from . import rail_space as space
from .rail_motion import read, secant
from .registration import HERE, digest

RISK = 0.0005
PHASE = 0.00014
SEED = 202612161710


def unique(cost, error):
    """No assignment optimisation. Require a single partner in both directions."""
    feasible = cost <= error
    if not (np.all(feasible.sum(0) == 1) and np.all(feasible.sum(1) == 1)):
        raise ValueError("Missing or ambiguous partner")
    return feasible.argmax(1), {
        "allowance": float(error),
        "largest_match": float(cost[feasible].max()),
        "nearest_alternative": float(cost[~feasible].min()),
    }


def match(left, right):
    # No names, reference frequencies, geometry or clock enter either comparison.
    a, b = left["weights"], right["weights"]
    error = max(left["error"]) + max(right["error"])
    perm, gaps = {}, {}
    for label, x, y in [("stops", a, b), ("homes", a.T, b.T)]:
        x, y = np.sort(x), np.sort(y)
        M = abs(x[:, None] - y).max(2)
        perm[label], gaps[label] = unique(M, error)
        gaps[label]["partners"] = perm[label].tolist()
    miss = abs(a - b[np.ix_(perm["stops"], perm["homes"])])
    assert np.all(miss <= left["error"] + right["error"][perm["homes"]])
    gaps["max_entry_error"] = float(miss.max())
    return perm, gaps


def calendars():
    # Unordered sets of eleven equally spaced marks in the local reference bank.
    return np.vstack(
        [np.arange(1024 - 10 * d)[:, None] + d * np.arange(11) for d in range(1, 103)]
    )


def date(data, reference, radius, bank):
    w, e = data["weights"], data["error"]
    rows = np.sort(reference[bank])
    losses = np.column_stack([abs(rows - np.sort(v)).max(1) for v in w.T])
    within = losses <= radius + e
    if within.sum() != 1:
        raise ValueError("No unique reference home and schedule")
    row, g = np.argwhere(within)[0]
    times = bank[row]
    order, gaps = unique(abs(reference[times, None] - w[:, g]), radius + e[g])
    return (
        int(g),
        order,
        {
            "reference_home": int(g),
            "stop_order": order.tolist(),
            "reference_indices": times.tolist(),
            "schedules": len(bank),
            "hypotheses": int(within.size),
            "runner_up": float(losses[~within].min()),
            "largest_schedule_allowance": float(max(e) + radius),
            **gaps,
        },
    )


def encode(row, n, names, stops, gain, energy, eps):
    """Use only the selected five complex modes. One transverse sign is set aside."""

    def selected(key, order):
        x = 2 * np.array(row[key])[order] / n - 1
        z = x[..., 0] + 1j * x[..., 1]
        return np.column_stack([z.mean(axis=2), (z[:, 1:, 0] - z[:, 1:, 1]) / (2j)])

    M = selected("calibrated", names)
    T = selected("unknown", stops)
    # Keep the same scaling and entrywise bound as the original mode reader.
    q = energy * np.sqrt(1 - (np.arange(1, 4) / 4) ** 2)
    divisor = np.r_[gain, gain[1:] * q[1:]]

    def real(z):
        v = z / divisor
        return np.c_[np.ones(len(v)), v.real, v.imag]

    D, Y = real(M), real(T)
    noise = np.r_[0, eps / divisor, eps / divisor]
    if np.linalg.svd(D, compute_uv=False)[-1] <= sqrt(len(D)) * np.linalg.norm(noise):
        raise ValueError("Unresolved calibration")
    inv = np.linalg.inv(D)
    p = Y @ inv
    error = 2 * noise @ abs(inv) + 1e-10
    assert np.all(p >= -error)
    return {
        "weights": p,
        "error": error,
        "noise": noise,
        "inv": inv,
        "table": np.c_[np.ones(11), M.real, M.imag],
    }


def chart(data, g, order, transverse, eps, step):
    # The phase inverse fixes its origin at entry zero. Move only the identified
    # reference home there and keep every other private name in its original order.
    ix = np.roll(np.arange(11), -g)
    row = {"calibration": data["table"][ix], "frequency_factor": 1.0}
    positions, bounds = space.reconstruct(
        row, 1, transverse[ix], 10 * eps, phase_radius=PHASE
    )
    X = positions[np.argsort(ix)]
    mean = data["weights"][order] @ X
    r = bounds["radius"]
    err = 2 * data["noise"] @ abs(data["inv"] @ X)
    rho = float(r + np.linalg.norm(err) + 1e-9)
    difference = np.diff(mean, axis=0)
    least = np.linalg.svd(difference, compute_uv=False)[-1] - 2 * sqrt(10) * rho
    assert least > 0
    rates = [secant(a, b, [0, 0], step, rho) for a, b in pairwise(mean)]
    speed = min(row["speed"][0] for row in rates)
    assert speed > 0
    return {
        "sites": X.tolist(),
        "position_radius": r,
        "means": mean.tolist(),
        "mean_radius": rho,
        "third_singular_lower": float(least),
        "gaps": bounds,
        "velocities": rates,
        "minimum_speed": speed,
    }


def compare(a, b, perm, g):
    X = np.array(a["sites"])
    Y = np.array(b["sites"])[perm]
    r, s = a["position_radius"], b["position_radius"]
    i, j = np.triu_indices(len(X), 1)
    d = abs(space.distances(X) - space.distances(Y))[i, j]
    mismatch = np.flatnonzero(d > 2 * (r + s))
    out = {
        "range_allowance": 2 * (r + s),
        "resolved_pairs": np.c_[i[mismatch], j[mismatch]].tolist(),
        "max_range_discrepancy": float(max(d)),
    }
    if len(mismatch):
        out["smallest_resolved"] = float(min(d[mismatch]))
        return out
    # Choose three well-separated axes in P alone, without consulting Q or names.
    tri = list(combinations([t for t in range(len(X)) if t != g], 3))
    sv = np.linalg.svd(X[tri], compute_uv=False)[:, -1]
    pick = tri[sv.argmax()]
    R, de, held = space.align(X, Y, r, s, pick)
    m = np.array(a["means"])
    z = np.array(b["means"])
    bound = a["mean_radius"] + b["mean_radius"]
    miss = np.linalg.norm(m @ R - z, axis=1)
    assert np.all(miss <= bound + de * np.linalg.norm(m, axis=1))
    v = np.diff(m, axis=0)
    diff = np.linalg.norm(v @ R - np.diff(z, axis=0), axis=1)
    assert np.all(diff <= 2 * bound + de * np.linalg.norm(v, axis=1))
    for x, y in zip(a["velocities"], b["velocities"], strict=True):
        assert max(x["speed"][0], y["speed"][0]) <= min(x["speed"][1], y["speed"][1])
    return {
        **out,
        "P_anchors": [g, *map(int, pick)],
        "least_anchor": float(max(sv) - sqrt(3) * r),
        "operator_error": de,
        "orthogonal": R.tolist(),
        "max_position_miss": held,
        "max_mean_miss": float(max(miss)),
        "max_displacement_miss": float(max(diff)),
    }


def make(seed=SEED):
    d, b, c = (read(k) for k in ("rail_dials", "rail_blind", "rail_clock"))
    assert d["blind_sha256"] == digest(HERE / "rail_blind.json")
    assert (
        d["signals_sha256"] == b["signals_sha256"] == c["inputs"]["rail_signals.json"]
    )
    energy, eps, gain = modes.units(d)
    assert np.arcsin(sqrt(2) * eps / min(gain)) + 1e-10 < PHASE
    assert abs(energy - 8 * np.pi / (7 * space.U)) < 1e-12
    referr = sqrt(log(4096 / RISK) / (2 * b["shots"])) + 1e-10
    rng = np.random.default_rng(seed)
    bank = calendars()
    hidden, data, times, frames, report = {}, {}, {}, {}, {}
    for role, panels in d["panels"].items():
        for h, row in panels.items():
            key = h + "_" + role
            home, visit = rng.permutation(11), rng.permutation(11)
            hidden[key] = home, visit
            data[key] = encode(row, d["shots"], home, visit, gain, energy, eps)
            ref = np.array(b["panels"][h]["origin"]) / b["shots"]
            g, o, timing = date(data[key], ref, referr, bank)
            times[key] = g, o
            assert timing["reference_indices"] == list(range(11))
            step = c["panels"][h]["step"]
            f = 10 * (2 * np.asarray(row["single"])[home, 0] / d["shots"] - 1)
            frame = chart(data[key], g, o, f, eps, step)
            frames[key] = frame
            report[key] = {"timing": timing, "geometry": frame}
    pairs = {}
    for left in ["P_outward", "P_classes"]:
        for right in ["Q_outward", "Q_classes"]:
            pm, out = match(data[left], data[right])
            g, o = times[left]
            j, v = times[right]
            assert pm["homes"][g] == j and np.array_equal(pm["stops"][o], v)
            out["geometry"] = compare(frames[left], frames[right], pm["homes"], g)
            pairs[left + "_" + right] = out

    # Open the keys, other bearing responses and independent ranges after inference.
    for key, (home, visit) in hidden.items():
        h, role = key.split("_")
        g, o = times[key]
        assert home[g] == 0 and np.array_equal(visit[o], np.arange(11))
        row = d["panels"][role][h]
        z = frames[key]
        X = np.array(z["sites"])[np.argsort(home)]
        check = space.checks(X, z["position_radius"], row, d["shots"], eps)
        direct = 10 * (2 * np.array(row["moving"]) / d["shots"] - 1) @ modes.SCALE
        er = 10 * eps * np.linalg.norm(abs(modes.SCALE).sum(0))
        miss = np.linalg.norm(direct - z["means"], axis=1)
        assert max(miss) <= er + z["mean_radius"]
        report[key]["reserved"] = {
            **check,
            "moving_max": float(max(miss)),
            "moving_bound": float(er + z["mean_radius"]),
            "home_key": home.tolist(),
            "stop_key": visit.tolist(),
        }
    for left in ["P_outward", "P_classes"]:
        for right in ["Q_outward", "Q_classes"]:
            out = pairs[left + "_" + right]
            for idx, axis in enumerate(["homes", "stops"]):
                assert np.array_equal(
                    hidden[left][idx], hidden[right][idx][out[axis]["partners"]]
                )
            geo = out["geometry"]
            names = []
            for i, j in geo["resolved_pairs"]:
                a, bx = sorted(hidden[left][0][[i, j]])
                names.append(modes.SITE[a] + modes.SITE[bx])
            geo["changed_ranges"] = sorted(names)
            assert sorted(names) == (
                [] if left[1:] == right[1:] else sorted(["JK", "JL", "KF", "LF"])
            )
    return {
        "scope": "2a and 2b. Common blinded mixed launch. Matched conditions on replicas, with the G clock only on corresponding triggers. No wall time or inferred optical path.",
        "source": {
            k: d[k] for k in ("release", "run", "seed", "manifest_sha256", "guide")
        },
        "inputs": {
            k + ".json": digest(HERE / (k + ".json"))
            for k in ("rail_dials", "rail_blind", "rail_clock")
        },
        "shuffle_seed": seed,
        "raw_sign_error": eps,
        "reference_error": referr,
        "failure_upper": modes.RISK + RISK + c["failure_upper"],
        "panels": report,
        "comparisons": pairs,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
