"""Two equal-energy impulse contrasts under the compact ball hypothesis."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_26 import crossing_action as action, flux_pair as f
from ..row_27 import direct_marks as marks

OUT = Path(__file__).with_suffix(".json")
NAMES = ("same", "opposite", "independent", "held")


def enclose(table, eps):
    # Each row holds measured slopes in the order NAMES.
    ux, uy = table[:, 0] - table[:, 1]
    vx, vy = table[:, 3] - 0.625 * table[:, 2]
    a, b = table[:, 2]
    assert b - eps > a + eps > 0 and min(ux, vx, uy, vy) > 2 * eps

    def interval(s, t, k):
        return [(t - k * eps) / (s + k * eps), (t + k * eps) / (s - k * eps)]

    def bounds(r):
        d = uy - r * ux
        ref = b - r * a
        e = (1 + r) * eps
        return [(d - 2 * e) / (ref + e), (d + 2 * e) / (ref - e)]

    def envelope(r):
        return [min(bounds(r)[0], bounds(1)[0]), max(bounds(r)[1], bounds(1)[1])]

    kmin = max((table[0] - eps) / (table[1] + eps))
    assert 0 < kmin < 1 and uy - ux > 4 * eps
    return dict(
        error_per_slope=eps,
        sign_contrast_interval=interval(ux, uy, 2),
        redistribution_interval=interval(vx, vy, 1.625),
        if_common_gain=dict(
            inferred_fractional_difference=envelope(0),
            radius_ratio_floor_if_nonnegative=kmin,
            inferred_fractional_difference_if_nonnegative=envelope(kmin),
        ),
    )


def run():
    raw = [m.OUT.read_bytes() for m in (action, marks, f)]
    a, m, c = map(json.loads, raw)
    assert (
        a["source"] == m["source"]
        and c["manifest_sha256"] == m["source"]["manifest_sha256"]
    )
    assert a["flux_pair_sha256"] == m["flux_pair_sha256"] == sha256(raw[2]).hexdigest()
    # Holder 124 uses the fluxes at 7,47 and the seam 170 reading.
    rec = a["registered"]
    gains = [row["gain"] for row in rec["calibrations"]]
    near = np.array(
        [
            action.recover(*rec["observations"][name]["excess_squares"], *gains[:2])
            for name in NAMES
        ]
    )
    # Holder 73 uses three raw flux squares at one face.
    remote = m["source_measurement"]
    u, v = np.array(remote["unit_flux_readings"]).T
    matrix = np.array([u * u, v * v, 2 * u * v]).T
    far = np.array(
        [
            np.linalg.solve(matrix, remote["trials"][name]["excess_squares"])
            for name in NAMES
        ]
    )
    coeff = np.array([r["coefficients"] for r in c["caps"][1:3]])
    slopes = coeff @ near.T
    np.testing.assert_allclose(slopes, coeff @ far.T, rtol=0, atol=2e-12)
    weights = coeff @ np.linalg.inv(matrix)
    error = abs(weights) @ (1e-6 + 4e-7 * (abs(u) + abs(v)) + 4e-14)
    assert max(error) < 0.00088
    return dict(
        source=m["source"],
        inputs={
            p.OUT.name: sha256(v).hexdigest()
            for p, v in zip((action, marks, f), raw, strict=True)
        },
        column_order=NAMES,
        row_faces=[r["faces"] for r in c["caps"][1:3]],
        slopes=slopes.tolist(),
        reader_73_weights=weights.tolist(),
        error_73_with_tighter_squares=error.tolist(),
        reader_124=enclose(slopes, 0.0022),
        reader_73=enclose(coeff @ far.T, 0.00088),
        surveyed_radii=None,
        measured_gravitating_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
