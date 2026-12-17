"""Two receivers reconstruct measurement statistics and a clock from their own rates.

Calibration is by the stated v4 law on the registered tree and the earlier
pilot records. The two local inversions use no launch labels or elapsed times.
"""

import json
from math import asin, log

import numpy as np
from scipy.linalg import schur

from . import end_span as span
from . import registration, survey

HERE = registration.HERE
INPUT = HERE / "end_records.json"
PAIRS = span.support.PAIRS
HORIZON = 6
BAND = 5e-6
ALLOWANCE = 1e-10
CUTS = (19, 85)


def layers():
    # Closed two-by-two rotations. Independent of the generator replay.
    e = (
        np.array(
            [
                sum((int(i <= k) - 3 * int(j <= k)) ** 2 for k in range(4))
                for i, j in PAIRS
            ]
        )
        / 108
    )
    g = np.pi / 4
    steps = []
    for k in (3, 2, 1, 0):
        permutation = list(range(5))
        permutation[k], permutation[k + 1] = k + 1, k
        move = np.array(
            [PAIRS.index((permutation[i], permutation[j])) for i, j in PAIRS]
        )
        diff = (e - e[move]) / 2
        h = np.hypot(g, diff)
        s = np.sin(h) / h
        phase = np.exp(-1j * (g + (e + e[move]) / 2))
        matrix = np.diag(phase * (np.cos(h) - 1j * s * diff))
        matrix[np.arange(20), move] += phase * 1j * s * g
        steps.append(matrix)
    return np.array(steps)


def after(steps, n):
    a, b, c, d = steps
    y = np.linalg.matrix_power(d @ c @ b @ a, n // 4)
    for layer in steps[: n % 4]:
        y = layer @ y
    return y


def coordinates(h):
    x = h[..., span.TRI[0], span.TRI[1]]
    return np.concatenate(
        (np.diagonal(h, axis1=-2, axis2=-1).real, x.real, x.imag), axis=-1
    )


def analysis(site, U, visits=span.VISITS):
    p = np.array([np.diag(row) for row in span.masks(site)])
    w = np.stack([np.linalg.matrix_power(U, k) for k in range(visits + 1)])
    adj = w.conj().transpose(0, 2, 1)
    one = adj[:, None] @ p @ w[:, None]
    i, j = np.triu_indices(visits + 1, 1)
    middle = p[None, :, None] @ one[j - i, None] @ p[None, :, None]
    two = adj[i, None, None] @ middle @ w[i, None, None]
    return np.vstack(
        (coordinates(one).reshape(-1, 400), coordinates(two).reshape(-1, 400))
    )


def joint(weights, transport):
    projectors = transport.conj()[:, :, None] * transport[:, None, :]
    return coordinates(projectors) @ weights


def matrix_element(weights, left, right):
    # <|right><left|> by its two real quadrature comparisons.
    e = np.outer(right, left.conj())
    return (
        coordinates((e + e.conj().T) / 2) + 1j * coordinates((e - e.conj().T) / (2j))
    ) @ weights


def clock(weights, records, U):
    tri, v = schur(U, output="complex")
    z = np.diag(tri)
    gap = float(np.min(abs(z[:, None] - z + 4 * np.eye(len(z)))))
    if gap < 0.02 or abs(U @ v - v * z).max() > 1e-12:
        raise ValueError("Unresolved guide beat")
    # The weights at the common release are read locally. They also give
    # the cycle-averaged reference because the spectrum is simple.
    rates = joint(weights, v.conj().T) @ records["0"]
    order = np.argsort(-rates)
    z, v, rates = z[order], v[:, order], rates[order]
    if min(rates) <= BAND or min(-np.diff(rates[:4])) <= 2 * BAND:
        raise ValueError("Modular pair ambiguous")
    angle = float(np.angle(z[0] / z[1]))
    if angle <= 0:
        raise ValueError("Opposite clock orientation")
    gaplo, gaphi = [log((rates[0] + d) / (rates[1] - d)) for d in (-BAND, BAND)]
    per = [(angle - 1e-9) / gaphi, (angle + 1e-9) / gaplo]
    grid = np.exp(1j * np.arange(HORIZON + 1) * angle)
    separation = float(min(abs(grid[1:] - 1)))
    reading = matrix_element(weights, v[:, 0], v[:, 1])
    initial = reading @ records["0"]
    inferred = {}
    phases = {}
    for key, r in records.items():
        y = reading @ r
        denom = min(abs(initial), abs(y))
        if denom <= BAND:
            raise ValueError("Vanishing clock")
        err = 2 * asin(BAND / denom) + 1e-8
        phase = float(np.angle(y / initial))
        dist = abs(np.angle(np.exp(1j * phase) / grid))
        candidates = np.flatnonzero(dist <= err)
        if len(candidates) != 1 or 2 * err >= separation:
            raise ValueError("Mark alias")
        inferred[key] = int(candidates[0])
        phases[key] = [phase, float(abs(y)), float(err)]
    third = float(np.angle(z[0] / z[2]))
    third_range = [
        per[i] * log((rates[0] + d) / (rates[2] - d))
        for i, d in enumerate((-BAND, BAND))
    ]
    third_error = [abs(float(np.angle(np.exp(1j * (a - third))))) for a in third_range]
    return {
        "simple_spectrum_gap": gap,
        "three_weights": rates[:3].tolist(),
        "phase_per_sweep": angle,
        "modular_gap": [gaplo, gaphi],
        "sweep_in_modular_units": per,
        "minimum_mark_separation": separation,
        "observed_phase_magnitude_allowance": phases,
        "elapsed_sweeps": inferred,
        "third_phase": third,
        "third_predicted_unwrapped": third_range,
        "third_discrepancy_endpoints": third_error,
    }


def decode(home, team, digits, positions):
    site = registration.GUIDE.index(home)
    steps = layers()
    U = after(steps, 4)
    observations = analysis(site, U)
    # All outputs below are linear combinations of local probabilities.
    weights = np.linalg.pinv(observations)
    # The numerical decoder is free to use any left inverse. Check it
    # against the certified gains as well as the direct response.
    defect = np.linalg.norm(weights @ observations - np.eye(400), ord=np.inf)
    if (
        defect > 1e-9
        or np.linalg.norm(weights, ord=np.inf) / (1 - defect)
        > {152: 2015, 153: 1813}[home]
    ):
        raise ValueError("Unresolved inverse or excessive amplification")
    rows = {code: np.array(row) / digits for code, row in team["marks"].items()}
    timing = clock(weights, rows, U)
    marks = timing["elapsed_sweeps"]
    if len(set(marks.values())) != len(rows):
        raise ValueError("Unmatched release or duplicate mark")
    local = joint(weights, np.eye(20))
    epochs = np.array(sorted(marks.values()))
    keys = sorted(marks, key=marks.__getitem__)
    table = np.stack([local @ rows[i] for i in keys])
    x = np.einsum("ti,ijk->tjk", table, positions[np.array(PAIRS)])
    displacement = np.diff(x, axis=0)
    durations = np.diff(epochs)
    per = timing["sweep_in_modular_units"]
    speed = displacement / durations[:, None, None]
    spectrum = np.linalg.svd(displacement.transpose(1, 0, 2), compute_uv=False)
    d = survey.ranges(positions)
    r = table @ np.array([d[i, j] ** 2 for i, j in PAIRS])
    held = {n: joint(weights, after(steps, n)) @ rows["0"] for n in CUTS}
    changes = [np.array(row) / digits for row in team["phase_controls"]]
    first = joint(weights, steps[0])
    return {
        "home": home,
        "clock": timing,
        "ordered_marks": keys,
        "sweeps": epochs.tolist(),
        "time_intervals": (durations[:, None] * np.array(per)).tolist(),
        "positions": x.tolist(),
        "velocity_per_sweep": speed.tolist(),
        "motion_singular_values": spectrum.tolist(),
        "mean_square_separation": r.tolist(),
        "placement_probability": table.tolist(),
        "predicted_cuts": {str(n): v.tolist() for n, v in held.items()},
        "max_rate_fit_residual": float(
            max(abs(observations @ (weights @ y) - y).max() for y in rows.values())
        ),
        "same_initial_placement_error": float(
            abs(local @ (changes[0] - changes[1])).max()
        ),
        "opposite_phase_next": [(first @ y).tolist() for y in changes],
        "opposite_phase_local_contrast": float(abs(changes[0] - changes[1]).max()),
    }


def align(data, pilot):
    a, b = 152, 153
    x, y = [survey.recover(pilot, h)[0] for h in (a, b)]
    left = decode(a, data["homes"][str(a)], data["scale"], x)
    right = decode(b, data["homes"][str(b)], data["scale"], y)
    if left["sweeps"] != right["sweeps"]:
        raise ValueError("Clock mismatch")
    turn = survey.exchange(pilot, a, b)
    shift = y[0] - x[0] @ turn
    np.testing.assert_allclose(turn.T @ turn, np.eye(3), atol=1e-11)

    def miss(name, rotation=False, offset=0):
        pred = np.array(left[name])
        if rotation:
            pred = pred @ turn + offset
        return float(abs(pred - right[name]).max())

    return [left, right], {
        "orthogonal": turn.tolist(),
        "translation": shift.tolist(),
        "matched_private_marks": list(
            zip(left["ordered_marks"], right["ordered_marks"], strict=True)
        ),
        "max_position_difference": miss("positions", True, shift),
        "max_velocity_difference": miss("velocity_per_sweep", True),
        "max_range_squared_difference": miss("mean_square_separation"),
        "max_joint_difference": miss("placement_probability"),
        "wrong_frame_difference": float(
            abs(
                np.array(left["positions"]) @ turn * np.array([1, -1, 1])
                + shift
                - right["positions"]
            ).max()
        ),
    }


def verify(panels):
    # Only after the independent decodes, open the experimental key
    # and the held terminal comparisons. Nothing here sets the clock.
    from . import end_records

    direct, controls = end_records.reference()
    consistent = []
    for entry in panels:
        marks = entry["clock"]["elapsed_sweeps"]
        assert {int(k): n for k, n in marks.items()} == end_records.NAMES[entry["home"]]
        consistent.append(
            {
                "home": entry["home"],
                "matched_joint_error": float(
                    max(
                        abs(direct[4 * n] - p).max()
                        for n, p in zip(
                            entry["sweeps"], entry["placement_probability"], strict=True
                        )
                    )
                ),
                "prediction_error": {
                    t: float(abs(direct[int(t)] - p).max())
                    for t, p in entry["predicted_cuts"].items()
                },
                "phase_control_error": float(
                    abs(np.array(controls) - entry["opposite_phase_next"]).max()
                ),
            }
        )
    return consistent


def make():
    data = json.loads(INPUT.read_bytes())
    assert data["source"]["pilot_sha256"] == registration.digest(HERE / "flight.json")
    panels, frames = align(data, survey.read())
    return {
        "scope": "One local label at each end, on independent launches. Measured pilot frames, supplied field and rate calibration. Means over positions, with no intermediate monitoring before each local trial.",
        "source": data["source"],
        "records_sha256": registration.digest(INPUT),
        "probability_allowance": ALLOWANCE,
        "clock_component_allowance": BAND,
        "prior_sweeps": [0, HORIZON],
        "panels": panels,
        "alignment": frames,
        "held": verify(panels),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
