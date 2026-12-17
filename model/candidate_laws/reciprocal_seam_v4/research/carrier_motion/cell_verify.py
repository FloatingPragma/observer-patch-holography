"""Open the withheld records, including the result of a forgotten stop."""

import json

import numpy as np

from . import axis_bulk as b
from . import axis_words as w
from . import cell_probe as probe
from . import cell_space as space


def load(key):
    return json.loads((w.HERE / f"cell_{key}.json").read_bytes())


def direct():
    _, _, launch, seats = w.apparatus()
    U = w.calibrated_period()
    first = np.linalg.matrix_power(U, 19) @ launch
    mask = seats == 1
    history = []
    a = first
    for _ in range(5):
        history.append(abs(a.sum(axis=1)) ** 2 @ mask / 20)
        a = U @ a
    # Use the full 140 amplitudes, retaining the unobserved neutral words
    # and all seven outcomes in the forgotten intervention.
    initial = (abs(first) ** 2).T @ mask
    last = (abs(U @ first) ** 2).T @ mask
    stop = mask.T[:, :, None] * first
    projected = np.sum(abs(U @ stop) ** 2, axis=0).T @ mask
    for comparison in (initial, last, projected):
        np.testing.assert_allclose(comparison, comparison[::-1], rtol=0, atol=2e-13)
    return np.asarray(history), initial[:10], last[:10], projected[:10]


def validate():
    names = load("space")
    data = load("probe")
    clock = load("clock")
    dial = load("choice")
    exact = load("radius")
    for record in (data, clock, dial, exact):
        assert record["source"] == names["source"]
    history, start, end, forgot = direct()
    controls = np.array(exact["six_recipes"]) - 0.1
    panels = []
    for team, record in enumerate(names["panels"]):
        rotations = probe.contrast(team)
        full = probe.marked(team, full=True)
        err = max(
            np.max(abs(full[57 + 3 * k] - p @ rotations[6]))
            for k, p in enumerate(history)
        )
        points = np.array(b.ruler(json.loads(b.INPUT.read_bytes()), team)["points"])
        d2 = ((points[:, None] - points[None]) ** 2).sum(2)
        geom = record["survey"]
        x = np.array(geom["points"])
        # True positions in the reader's own realization of the anchor frame.
        y, _ = space.recover(d2, data["panels"][team]["anchors"])
        ground = np.array(
            [row["terminal_hit"] for row in clock["receivers"][team]["held"][:5]]
        )
        np.testing.assert_allclose(
            ground, history[:, w.HOMES[team]], atol=1e-12, rtol=0
        )
        unit = record["duration_used"]
        v = np.diff(history @ y, axis=0) / unit
        mixtures = np.asarray(dial["panels"][team]["recipes"]) - 0.1
        markers = np.array([y[1] - y[0], y[2] - y[1], y[4] - y[3]])
        reference = (
            np.stack([sgn * axis for axis in markers for sgn in (1, -1)]) * 0.001
        )
        np.testing.assert_allclose(controls @ end @ y, reference, rtol=0, atol=1e-12)
        raw = history @ d2[6]
        observed = record["msd_measured"]
        assert np.max(abs(observed - raw)) < names["range_error"]
        # Every probability, range, position and mean velocity at all five stops.
        panels.append(
            {
                "receiver": record["observer"],
                "max_full_detector_difference": float(err),
                "max_site_probability_error": float(
                    abs(record["probabilities"] - history).max()
                ),
                "max_chart_error": float(abs(x - y).max()),
                "max_position_error": float(
                    abs(record["positions"] - history @ y).max()
                ),
                "max_velocity_error": float(abs(record["velocities"] - v).max()),
                "msd_error": float(abs(observed - raw).max()),
                "max_held_msd_residual": float(
                    abs(np.asarray(observed) - record["msd_forecast"]).max()
                ),
                "first_law_drift_from_counts": float(abs(mixtures @ start).max()),
                "sampled_next_mean_shifts": (mixtures @ end @ y).tolist(),
                "sampled_shift_error": float(
                    abs(
                        mixtures @ end @ y - 0.0007 * np.vstack([np.eye(3), -np.eye(3)])
                    ).max()
                ),
                "certified_arm_shifts": (controls @ end @ y).tolist(),
                "max_forgotten_mean_shift": float(abs(controls @ forgot @ y).max()),
            }
        )
    return {
        "source": names["source"],
        "scope": "Independent direct charge propagation with withheld location names and a second calculation resolving position and discarding its outcome at 57. All comparisons in the same finite sector. Velocity checks use the calibrated midpoint.",
        "direct_laws": history.tolist(),
        "max_fixed_law_drift": float(abs(controls @ start).max()),
        "max_forgotten_law_drift": float(abs(controls @ forgot).max()),
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(validate(), indent=1, allow_nan=False))
