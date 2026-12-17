"""Compare forecasts with *monitored* two-body paths and a one-stop ambiguity."""

import json

import numpy as np
from scipy.linalg import schur

from . import end_history as history
from . import end_span, registration, survey
from .support import PAIRS

HERE = registration.HERE
PREVIOUS = HERE / "end_history.json"
TARGET = [(0, 4), (1, 0), (2, 1), (3, 2)]


def name(j):
    x, y = PAIRS[j]
    return "ABCDE"[x] + "ABCDE"[y]


def word(v):
    return [PAIRS.index(q) for q in v]


def stationary(U):
    """Construct two mixtures indistinguishable at both ends at any single sweep."""
    _, v = schur(U, output="complex")
    z = abs(v) ** 2
    p = end_span.masks(0)[:, None, :] * end_span.masks(4)[None, :, :]
    p = p.reshape(-1, 20)
    base = p @ z
    assert np.linalg.matrix_rank(base) == 7
    # Aggregate over placement reports at the two end labels. Seek a
    # contrast at the internal joint placement BC outside that row span.
    test = z[PAIRS.index((1, 2))]
    residual = test - test @ np.linalg.pinv(base) @ base
    pos = np.maximum(0, residual)
    neg = np.maximum(0, -residual)
    pos /= pos.sum()
    neg /= neg.sum()
    diff = pos - neg
    out = {
        "joint_end_outcomes": int((p.sum(axis=1) > 0).sum()),
        "largest_one_stop_difference": float(abs(base @ diff).max()),
        "BC_probabilities": [float(test @ pos), float(test @ neg)],
        "largest_two_stop_differences": [],
    }
    for site in (0, 4):
        masks = end_span.masks(site)
        # Answer after two retained projections. Evaluate in the eigenbasis.
        r = []
        for n in range(1, 13):
            evolved = np.linalg.matrix_power(U, n)
            for m in masks:
                r.extend(masks @ (abs(evolved @ (m[:, None] * v)) ** 2) @ diff)
        out["largest_two_stop_differences"].append(float(abs(np.array(r)).max()))
    return out


def path_law(first, second, third):
    return np.einsum("i,ji,kj->ijk", first, second, third)


def independent():
    from .end_records import apparatus

    sector, order, _ = apparatus()
    # Each sharp terminal question discloses the full cut string. After
    # the outcome, the next segment starts at that placement.
    p, q = [
        np.column_stack(
            [abs(sector.evolve(lag, initial=v)[order]) ** 2 for v in np.eye(20)[order]]
        )
        for lag in (4, 8)
    ]
    initial = PAIRS.index((0, 4))
    return path_law(p[:, initial], q, p), abs(sector.evolve(16)[order]) ** 2


def signed_cuts(positions):
    links = np.diff(positions, axis=0)
    labels = np.array(PAIRS)
    u = labels[:, 0, None] <= np.arange(4)
    v = labels[:, 1, None] <= np.arange(4)
    field = u.astype(int) - 3 * v
    colour = np.isin(field, [1, -2])
    lower = np.isin(field, [-3, -2])
    assert np.array_equal(colour, u) and np.array_equal(lower, v)
    return field, positions[0] + (~np.stack((colour, lower), axis=1)).astype(
        float
    ) @ links


def make():
    panel = json.loads(PREVIOUS.read_bytes())
    assert panel["records_sha256"] == registration.digest(history.INPUT)
    pilot = survey.read()
    x, y = [survey.recover(pilot, h)[0] for h in (152, 153)]
    f, byfield = signed_cuts(y)
    byword = x[np.array(PAIRS)]
    turn = survey.exchange(pilot, 152, 153)
    shift = y[0] - x[0] @ turn
    times = np.array(panel["panels"][0]["sweeps"])
    assert np.array_equal(times, [0, 1, 3, 4])
    U = history.after(history.layers(), 4)
    preds = [
        path_law(np.array(a["placement_probability"])[1], abs(U @ U) ** 2, abs(U) ** 2)
        for a in panel["panels"]
    ]
    # Compare current readings from the two local histories with a distinct
    # experiment that resolves every intermediate cut.
    actual, unmonitored = independent()
    ids = word(TARGET)
    paths = np.column_stack(
        [np.full(8000, ids[0]), np.indices((20, 20, 20)).reshape(3, -1).T]
    )
    steps = np.diff(byword[paths], axis=1)
    sv = np.linalg.svd(steps.transpose(0, 2, 1, 3), compute_uv=False)
    qualify = sv[:, :, -1].min(axis=1) > 0.01
    best = int(np.argmax(qualify * actual.ravel()))
    assert ids == paths[best].tolist()
    speeds = np.diff(byword[ids], axis=0) / np.diff(times)[:, None, None]
    other = np.diff(byfield[ids], axis=0) / np.diff(times)[:, None, None]
    return {
        "scope": "Both tags read sharply on distinct copies from the clock calibration. Placement records before the end change the later probabilities.",
        "source": panel["source"],
        "forecast_sha256": registration.digest(PREVIOUS),
        "matched_sweeps": times.tolist(),
        "history_law_max_errors": [float(abs(p - actual).max()) for p in preds],
        "number_of_paths": int(actual.size),
        "geometrically_resolved_strings": int(qualify.sum()),
        "probability_both_nonplanar_above_threshold": float(
            actual.ravel()[qualify].sum()
        ),
        "threshold": 0.01,
        "control_omit_two_intermediate_reads": float(
            abs(actual.sum(axis=(0, 1)) - unmonitored).max()
        ),
        "example": {
            "labels": [name(i) for i in ids],
            "electric": f[ids].tolist(),
            "probability": float(actual[tuple(ids[1:])]),
            "position_152": byword[ids].tolist(),
            "position_153": byfield[ids].tolist(),
            "velocity_per_sweep_152": speeds.tolist(),
            "velocity_per_sweep_153": other.tolist(),
            "squared_separations": np.sum(
                np.diff(byfield[ids], axis=1)[:, 0] ** 2, axis=1
            ).tolist(),
            "smallest_singular_values": sv[best, :, -1].tolist(),
            "position_error": float(
                abs(byword[ids] @ turn + shift - byfield[ids]).max()
            ),
            "velocity_error": float(abs(speeds @ turn - other).max()),
        },
        "stationary_control": stationary(U),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
