"""Finite exterior words in scans of three equal-volume regions.

At the stop reveal charge placement as side information. Measure the
unknown colour once, at the holder where it arrives. The register keeps
the letter on the side with that holder. The scan changes the question
put to the same releases. No gravitational deformation is prescribed.
"""

import json
from math import log, prod

import numpy as np

from . import bodies, registration

HERE = registration.HERE
# Three side lengths in half-units. All triples have equal sum and product.
SHAPES = ((6, 8, 25), (5, 10, 24), (4, 15, 20))
M = 8
PERR = 5e-6


def geometry(shape):
    a, b, c = shape
    return prod(shape) / 8, (a + b + c) / 2, (a * b + b * c + a * c) / 2


def placements(writes):
    # All three colours, every allowed placement, no intermediate monitoring.
    probs = []
    for letter in (1, 2, 3):
        sector, order, _ = bodies.apparatus((0, 4), letter)
        amp = sector.evolve(writes)[order]
        charge = np.array(
            [
                sum(
                    abs(y) ** 2
                    for y, (i, _) in zip(amp, bodies.PAIRS, strict=True)
                    if i == j
                )
                for j in range(5)
            ]
        )
        for idx, (i, _) in zip(order, bodies.PAIRS, strict=True):
            owner = sector.owners.index(registration.GUIDE[i])
            assert sector.words[idx][owner] == letter
        probs.append(charge)
    np.testing.assert_allclose(probs, [probs[0]] * 3, atol=1e-12, rtol=0)
    np.testing.assert_allclose(sum(probs[0]), 1, atol=1e-12, rtol=0)
    return probs[0]


def scan(x, shape):
    # No areas or inside/outside probabilities supplied. Enumerate the
    # entire finite set of translated half-open questions at midpoints.
    axes = np.array(shape) * M // 2
    trials = prod(map(int, axes))
    hits = []
    for j in range(3):
        lengths = np.roll(axes, j)
        grid = (np.indices(lengths).reshape(3, -1).T + 0.5) / M
        row = []
        for d in x:
            at = grid + d
            inside = np.all((at >= 0) & (at < lengths / M), axis=1)
            row.append(int(trials - inside.sum()))
        hits.append(row)
    return {
        "sides_in_half_units": list(shape),
        "translations_each": trials,
        "outside_counts_by_orientation": hits,
    }


def calibration(points, shape):
    # Compute the prediction entirely from the measured displacement grid.
    V, L, A = geometry(shape)
    m = np.rint(abs(points) * M) / M
    if np.any(m >= min(shape) / 2):
        raise ValueError("The short step restriction fails")
    a, b, c = m.T
    slope = (a + b + c) / (6 * V)
    offset = (a * b * c - L * (a * b + a * c + b * c) / 3) / V
    return slope, offset, A


def match(grid, positions, probabilities):
    V, L, _ = geometry(SHAPES[0])
    assert all(geometry(s)[:2] == (V, L) for s in SHAPES)
    expected = []
    results = []
    control = []
    for rec, shape in zip(grid, SHAPES, strict=True):
        y = np.array(rec["outside_counts_by_orientation"]) / rec["translations_each"]
        slope, bias, area = calibration(positions, shape)
        p = y.mean(axis=0)
        np.testing.assert_allclose(p, bias + slope * area, atol=1e-14, rtol=0)
        rate = probabilities @ slope
        if rate <= 0:
            raise ValueError("No transported letter")
        q = float(probabilities @ p)
        g = float(probabilities @ bias)
        est = (q - g) / rate
        expected.append(q)
        control.append(float(probabilities @ y[0]))
        results.append(
            {
                "transverse_area": area,
                "outside_probability": q,
                "area_from_words": float(est),
                "mean_exterior_log_count": q * log(3),
                "conditional_interior_entropy": (1 - q) * log(3),
                "no_rotation_area_estimate": (control[-1] - g) / rate,
            }
        )
    # If only the *difference* is used, the common offset cancels.
    # Every marginal endpoint uses four measured pair probabilities.
    # The detected outside fraction may have a further 1e-5 error.
    err = 4 * PERR * sum(slope)
    assert rate > err
    observed = expected[-1] - expected[0]
    lo = (observed - 2e-5) / (rate + err)
    hi = (observed + 2e-5) / (rate - err)
    assert lo > 0 and lo <= 21 <= hi
    return {
        "boxes": results,
        "slope_nats_per_area": float(rate * log(3)),
        "extreme_area_difference_interval": [float(lo), float(hi)],
        "maximum_area_error_without_rotation": float(
            max(
                abs(u["transverse_area"] - u["no_rotation_area_estimate"])
                for u in results
            )
        ),
        "log_count_loss_large_to_small": observed * log(3),
    }


def make():
    raw = json.loads((HERE / "rim_readings.json").read_bytes())
    position = json.loads((HERE / "rim_positions.json").read_bytes())
    body = json.loads((HERE / "end_history.json").read_bytes())
    joined = json.loads((HERE / "tap_join.json").read_bytes())
    for key in ("manifest_sha256", "archive_sha256"):
        assert (
            raw["source"][key]
            == position["source"][key]
            == body["source"][key]
            == joined["source"][key]
        )
    panels = position["panels"]
    x, y = [np.asarray(r["guide"]) for r in panels]
    y = (y - y[0]) @ np.asarray(position["orthogonal"]).T
    x = x - x[0]
    grid = [scan(x, s) for s in SHAPES]
    assert grid == [scan(y, s) for s in SHAPES]
    # Each team compares its own errors with the distance to a cell wall.
    margins = []
    for d, panel in zip([x, y], panels, strict=True):
        wall = float((0.5 - abs(M * d - np.rint(M * d))).min() / M)
        uncertainty = 2 * panel["position_radius"] + 1e-10
        if wall <= uncertainty:
            raise ValueError("Ambiguous side of the cut")
        margins.append({"wall_distance": wall, "allowance": uncertainty})
    marks = []
    for sweep in (1, 4):
        estimates = []
        labels = []
        for team, clock in zip(body["panels"], joined["teams"], strict=True):
            i = team["sweeps"].index(sweep)
            label = team["ordered_marks"][i]
            assert clock["field_writes"][label] == 4 * sweep
            labels.append(label)
            z = team["placement_probability"][i]
            estimates.append(
                [
                    sum(u for u, (a, _) in zip(z, bodies.PAIRS, strict=True) if a == j)
                    for j in range(5)
                ]
            )
        p = placements(4 * sweep)
        assert np.max(abs(np.array(estimates) - p)) < 4 * PERR
        result = match(grid, x, p)
        second = match(grid, y, p)
        assert result == second
        marks.append(
            {
                "sweep": sweep,
                "marks": labels,
                "free_writes": 4 * sweep,
                "predicted": estimates,
                "checked_positions": p.tolist(),
                **result,
            }
        )
    return {
        "scope": "2a and 2b. A supplied uniform hidden colour and a fixed translated scan of boxes in material units. Conditional on measured terminal placement and scan setting. Volume and area are Euclidean in this ruler. No identification with proper lengths or source-induced shape change.",
        "source": body["source"],
        "sha256": {
            name: registration.digest(HERE / name)
            for name in (
                "rim_positions.json",
                "rim_readings.json",
                "tap_join.json",
                "end_history.json",
            )
        },
        "volume": geometry(SHAPES[0])[0],
        "sum_of_lengths": geometry(SHAPES[0])[1],
        "grid_per_unit": M,
        "support": ["colour 1", "colour 2", "colour 3"],
        "margins": margins,
        "scans": grid,
        "pair_rate_allowance": PERR,
        "assumed_outside_probability_error": 1e-5,
        "appointments": marks,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
