"""A one-mark release comparison with reserved field and count predictions."""

import json
from math import exp, sqrt

import numpy as np

from . import seam_count
from .registration import HERE, digest

RAW = HERE / "wick_track_source.json"
EPS = 2e-7
MASK = np.array([(-1) ** i.bit_count() for i in range(16)])
FREQ = 4e-6


def difference(panel):
    x = np.asarray(panel)
    assert x.shape[0] == 2 and x.shape[2:] == (16, 2)
    return MASK @ ((x[0] - x[1]) / 2)


def contrast(entry):
    ref, z, w = map(
        difference, [entry["references"], entry["main"], entry["companion"]]
    )
    c = complex(ref[1, 1], ref[0, 1])
    q = z[:, 1] + 1j * w[:, 1]
    square = max(np.max(abs(a[:, 0])) for a in (ref, z, w))
    return c, q, float(square)


def infer(entry):
    # Only the first panel of each observer is passed to this reader.
    c, q, square = contrast(entry)
    if abs(c) < 1 or square > 16 * EPS:
        raise ValueError("unresolved reference or uncancelled square")
    alpha = q / c
    if np.max(abs(alpha)) > 1.001:
        raise ValueError("release fractions exceed unity")
    motion = alpha / (1 + abs(alpha) ** 2)
    return {
        "mark": entry["writes"],
        "reference": [c.real, c.imag],
        "reference_norm": abs(c),
        "relative_errors": 2 * sqrt(2) * 16 * EPS / abs(c),
        "release_weights": np.column_stack((alpha.real, alpha.imag)).tolist(),
        "offsets": (-motion.imag).tolist(),
        "velocities": motion.real.tolist(),
    }


def controls(rows, solution):
    r = np.array(solution["release_weights"])
    a = r[:, 0] + 1j * r[:, 1]
    worst = 0.0
    lost = set()
    for entry in rows[1:]:
        c, y, _ = contrast(entry)
        err = abs(c) * solution["relative_errors"] + sqrt(2) * 32 * EPS
        pred = a * c
        if max(abs(y - pred)) > err:
            raise ValueError("a held field comparison disagrees")
        worst = max(worst, float(max(abs(y - pred))))
        # Drop the linked quarter-turn in the companion only.
        lost.update(np.flatnonzero(abs(pred.real - y.imag) > err).tolist())
    return {
        "reserved_real_means": 4 * len(a),
        "worst_mean_gap": worst,
        "max_square": max(contrast(row)[-1] for row in rows),
        "wrong_companion_excluded": len(lost),
    }


def forecast(records, shots, home, solution):
    shift, _ = seam_count.calibration(home)
    x = np.array(solution["offsets"])
    v = np.array(solution["velocities"])
    error = solution["relative_errors"]
    worst = radius = 0.0
    missing = [set() for _ in range(3)]
    primary = []
    for row in records:
        time = row["mark_128"] / 128 + shift
        normal = row["axis"][2] / np.linalg.norm(row["axis"])
        a, b = seam_count.row(time)
        draws = np.array(row["draws"]) / shots
        assert np.all(draws >= 0) and np.all(draws.sum(axis=1) == 1.0)
        h = draws[:, 1] + draws[:, 2]
        assert min(h) > 0.17
        y = (draws[:, 1] - draws[:, 2]) / h
        pred = (a * x + b * v) * normal
        bound = np.hypot(a, b) * error + 2 * FREQ / h + 1.1e-5
        if max(abs(y - pred) - bound) > 0:
            raise ValueError("held count contrast disagrees")
        worst = max(worst, float(max(abs(y - pred))))
        radius = max(radius, float(max(bound)))
        if normal == 1.0 and time <= 1:
            primary.append((a, b, y))
        for j, p in enumerate([-pred, normal * a * x, normal * b * v]):
            missing[j].update(np.flatnonzero(abs(p - y) > bound).tolist())
    # Counts alone compare the first two positions independently.
    mat = np.array([item[:2] for item in primary])
    fit = np.linalg.solve(mat, np.stack([item[2] for item in primary]))
    return {
        "reserved": len(records) * len(x),
        "max_error": worst,
        "max_allowance": radius,
        "count_only_gaps": np.max(abs(fit - [x, v]), axis=1).tolist(),
        "excluded_reflected_stationary_centred": [len(a) for a in missing],
    }


def invert_counts(records, shots, home):
    # Neither surface weights nor the velocities are used. The four-mode
    # shape with no tangential dipole and the two lifetime marks suffice.
    shift, _ = seam_count.calibration(home)
    rows = []
    versions = []
    for r in records:
        a = r["mark_128"] / 128 + shift
        if r["axis"] != [0, 0, 1] or a > 1:
            continue
        rows.append(seam_count.row(a))
        y = np.asarray(r["draws"]) / shots
        assert min(y[:, 0]) > 0.36 and min(y[:, 3]) > 0.12
        d = y[:, 1] - y[:, 2]
        versions.append([d / y[:, 3], 3 * d / y[:, 0]])
    inv = np.linalg.inv(rows)
    bound = np.max(abs(inv).sum(axis=1)) * np.array(
        [4 * FREQ / 0.12 + 2.2e-5, 8 * FREQ / 0.36 + 2.2e-5]
    )
    coeff = np.einsum("ij,jkn->kni", inv, np.array(versions))
    # The solution in order -t, s.
    return np.stack([coeff[:, :, 1], -coeff[:, :, 0]], axis=-1), bound


def agree(counts, limits, solution):
    ref = np.array(solution["release_weights"])
    gaps = np.max(abs(counts - ref), axis=(1, 2))
    allowances = limits + solution["relative_errors"]
    if any(gaps > allowances) or max(gaps + allowances) >= 1 / 12:
        raise ValueError("the two preparations need different fractions")
    all_readings = np.concatenate((ref[None, :, :], counts))
    keys = np.rint(12 * all_readings)
    assert np.all(keys == keys[:1]) and np.max(abs(keys).sum(axis=2)) <= 12
    assert np.all(
        abs(all_readings - keys / 12)
        <= np.r_[solution["relative_errors"], limits][:, None, None]
    )
    return {
        "max_component_gaps": gaps.tolist(),
        "combined_allowances": allowances.tolist(),
        "common_twelfths": keys[0].astype(int).tolist(),
    }


def make():
    raw = json.loads(RAW.read_bytes())
    assert digest(HERE / "wick_release_signs.json") == raw["prior"]
    reverse = {
        k: invert_counts(v, raw["shots"], k) for k, v in raw["limiting_counts"].items()
    }
    teams = {k: infer(v[0]) for k, v in raw["surface"].items()}
    for k, sol in teams.items():
        sol["agreement"] = agree(*reverse[k], sol)
        sol["field"] = controls(raw["surface"][k], sol)
        sol["counts"] = forecast(raw["limiting_counts"][k], raw["shots"], k, sol)
    delta = np.array(
        [
            np.array(teams["L"][key]) - teams["R"][key]
            for key in ["offsets", "velocities"]
        ]
    )
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in (RAW, seam_count.RULER)},
        "teams": teams,
        "finite_mean_allowance": EPS,
        "cross_position_gap_to_five": float(
            np.max(abs(np.stack([delta[0], delta[0] + 5 * delta[1]])))
        ),
        "frequency_risk": 2
        * 5
        * 2
        * 8
        * len(delta[0])
        * exp(-2 * raw["shots"] * FREQ**2),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
