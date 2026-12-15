"""Modal changes in seven joint records, compared with positive spatial kernels."""

import json
from pathlib import Path

import numpy as np

from . import guide_entropy as q

OUT = Path(__file__).with_suffix(".json")


def read(t, r=0.5):
    omega, modes, _ = q.g.still_map()
    # Projectors at five from the stationary action. Terminal sightings
    # and joint records on matched fresh copies at t.
    u = q.g.f.propagator(q.g.a.LAYERS, 5, t)
    modes = u @ modes @ u.conj().T
    sign = q.word_rates(modes)
    reference = (1 - r) * sign.mean(0) + r * sign[0]
    slopes = []
    for group in q.groups():
        p = q.local(sign, group)
        slopes.append(-(p[1:] - p[0]) @ np.log(q.local(reference, group)))
    point = np.array(slopes)
    ids = [q.g.ALL.index(i) for i in "BCD"]
    centre = modes[:, ids][:, :, ids]
    n = np.trace(centre, axis1=1, axis2=2).real
    f = centre.sum(axis=(1, 2)).real
    full = np.log(4 / (1 - r)) * (n - 3 / 7) + np.log((1 + 2 * r) / (1 - r)) * (
        3 / 7 - f / 3
    )
    return dict(
        slopes=q.pack(point),
        sum_over_omega=q.pack(point.sum(0) / omega[1:]),
        centre_population=q.pack(n),
        centre_full_slope=q.pack(full),
    )


def chart():
    b2 = (1 + 1 / np.sqrt(5)) / 2
    h2 = (1 - 2 / np.sqrt(5)) / 3
    return np.diag(np.sqrt([b2 / 3, b2, h2])) @ q.g.f.registration()[2]


def kernel(R, x):
    return np.maximum(
        1 - ((chart()[:, :, None] - x[:, None, :]) ** 2).sum(axis=0) / R**2, 0
    )


def control(R, ratios):
    # One support point per holder followed by a point outside all regions.
    x = chart()
    x[2] += np.where(x[2] > 0, 1, -1) * np.sqrt(R * R - 1)
    x = np.column_stack([x, [0, 0, 3 * R]])
    gain = R**2 * max(ratios.sum(0))
    weights = R**2 * ratios / gain
    return x, gain, np.vstack([weights, 1 - weights.sum(0)])


def receipt():
    return dict(
        manifest_sha256=q.g.a.DATA["manifest_sha256"],
        scale=q.SCALE,
        regions=q.groups(),
        radius_min_exclusive=1,
        frequency=q.pack(q.g.a.modes()[0]),
        slope_columns="nonzero modes 1 through 6",
        centre_columns="all modes 0 through 6",
        quiet_fraction="1/2",
        reports={str(t): read(t) for t in range(5, 9)},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
