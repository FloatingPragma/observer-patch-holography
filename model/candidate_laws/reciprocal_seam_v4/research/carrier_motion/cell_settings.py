"""Ten sharp neutral preparations for a position and velocity comparison.

The first six settings use the existing measured receiver calibration.
The next four insert the inverse rotation of one reference route at
release. No part of the detector reads out where the visitor finished.
"""

import json

import numpy as np

from . import axis_tapes as t
from . import axis_words as w
from . import cell_probe as probe
from . import cell_space as space


def frequencies():
    _, _, source, seats = w.apparatus()
    u = t.native_period()
    starts = np.linalg.matrix_power(u, 19) @ source[:, :10]
    first = abs(starts.T) ** 2 @ (seats == 1)
    last = abs((u @ starts).T) ** 2 @ (seats == 1)
    return first, last


def sample(mounted=False):
    src = w.apparatus(mounted)[0]
    first, last = frequencies()
    panels = []
    for i, home in enumerate(w.HOMES):
        rng = np.random.default_rng(842622 + i)
        f = probe.contrast(i)
        x = first @ f[6][:, list(probe.SETTINGS[i])]
        # Reference a imposes the reverse transport from a to 7 on
        # the initial colour. In this arm there is no position reading
        # at 57. Every one of the seven alternatives contributes.
        y = last @ (-f[list(probe.ANCHORS[i])] @ probe.weights() / probe.D**2).T
        panels.append(
            {
                "observer": src["holders"][home],
                "pulse_indices": probe.SETTINGS[i],
                "anchors": probe.ANCHORS[i],
                "at_first": rng.binomial(probe.N_FINE, (1 + x) / 2).tolist(),
                "at_next": rng.binomial(probe.N, (1 + y) / 2).tolist(),
            }
        )
    return {
        "source": src,
        "scope": "Fresh matched unmonitored releases. The receiver gets the counts below, the receiver's own calibration and the clock marks. Complementary neutral words are represented once.",
        "preparations": [
            "".join(str(x) for x in w0) for w0 in t.rim_budget.n.WORDS[:10]
        ],
        "ranges": probe.N,
        "single_angle": probe.N_FINE,
        "panels": panels,
    }


def decode(record, geometry, clock):
    assert record["source"] == geometry["source"] == clock["source"]
    assert (
        record["ranges"] == geometry["range_trials"]
        and record["single_angle"] == geometry["amplitude_trials"]
    )
    er, es = space.errors(geometry)
    teams = []
    for raw, cal, tm in zip(
        record["panels"], geometry["panels"], clock["receivers"], strict=True
    ):
        assert raw["observer"] == cal["observer"] == tm["receiver"]
        assert (
            raw["anchors"] == cal["anchors"]
            and raw["pulse_indices"] == cal["pulse_indices"]
        )
        a = np.vstack(
            [np.ones(7), space.signed(cal["standards"], record["single_angle"])]
        )
        right = np.column_stack(
            [np.ones(10), space.signed(raw["at_first"], record["single_angle"])]
        )
        p = np.linalg.solve(a, right.T).T
        sigma = np.linalg.svd(a, compute_uv=False)[-1]
        ep = 2 * np.sqrt(6) * es / sigma + 1e-10
        distance = (
            space.signed(raw["at_next"], record["ranges"])
            * 3
            * geometry["degree"] ** 2
            / 128
        )
        projection = (distance[:, :1] - distance[:, 1:]) / 2
        # Center only the three projected columns. The first block
        # contains the constant vector, preserving all weight changes.
        B = np.column_stack([p, projection - projection.mean(axis=0)])
        bound = np.sqrt(10 * (ep**2 + 3 * er**2))
        floor = float(np.linalg.svd(B, compute_uv=False)[-1] - bound)
        if floor <= 0:
            raise ValueError("Position and displacement changes cannot be separated")
        peak = float(np.linalg.svd(p, compute_uv=False)[-1] - np.sqrt(10) * ep)
        # Each weight starts at .1. For the full position law fixed,
        # a change d in the next mean gives a projected change of norm
        # at most sqrt(trace G) times its length.
        _, _, _, frame = space.ranges(cal, geometry)
        base, *other = cal["anchors"]
        x = np.array(frame["points"])
        width = np.sqrt(np.sum((x[other] - x[base]) ** 2) + 3 * er)
        step = 0.1 * floor / width
        # With the observation set of the first home held fixed, build
        # six approximate mixture controls before checking their rates.
        axis = x[other] - x[base]
        recipes = []
        for change in np.vstack([np.eye(3), -np.eye(3)]):
            y = np.r_[np.zeros(7), axis @ change]
            wgt = 0.1 + np.linalg.solve(B.T, y) * 0.0007
            assert min(wgt) > 0 and abs(wgt.sum() - 1) < 1e-10
            recipes.append(wgt.tolist())
        # Joint neighbourhood: any small move e in the six-dimensional
        # zero-sum subspace, and any small change of next mean d.
        teams.append(
            {
                "observer": raw["observer"],
                "first_probabilities": p.tolist(),
                "mean_squared_ranges": distance.tolist(),
                "full_position_singular_lower": float(peak),
                "joint_matrix_allowance": float(bound),
                "joint_singular_lower": floor,
                "anchor_frobenius_upper": float(width),
                "next_mean_ball_radius": float(step),
                "velocity_ball_radius_per_reference_unit": float(
                    step / tm["modular_per_visit"][1]
                ),
                "recipes": recipes,
            }
        )
    return {
        "source": record["source"],
        "scope": "Conditional simultaneous lower bounds for a neighbourhood of attainable mean velocities at a fixed seven-outcome position law. Time conversion uses matched periods of a separate reference preparation. The numerical recipes are approximations.",
        "panels": teams,
    }


if __name__ == "__main__":
    import sys

    if "--decode" in sys.argv:
        report = decode(
            json.loads((w.HERE / "cell_settings.json").read_bytes()),
            json.loads(space.INSTRUMENT.read_bytes()),
            json.loads(space.CLOCK.read_bytes()),
        )
    else:
        report = sample("--mounted" in sys.argv)
    print(json.dumps(report, indent=1, allow_nan=False))
