"""Two positions from disjoint receiver readings and an independent
reconstruction from six arrival frequencies at one address.
"""

import json
from math import exp

import numpy as np

from . import arrival_geometry as view
from . import contrast_bounds as cb
from . import kinematic_bounds
from .registration import HERE, digest

FILE = HERE / "kinematic_source.json"
E_WRITES = (4, 5, 9, 10, 14, 18)
SITES = ((3, 5), (2, 6))


def coefficients():
    # For each unknown contact, its two diagonal transmissions, real
    # interference and imaginary interference. Divide by two for the
    # independent fair draw of contacts only when forming a probability.
    table = np.stack([view.calibration(site, 24) for site in (4, 0)], axis=2)
    return table / np.exp2(np.arange(3, 25))[:, None, None, None]


def presence(table, holder):
    row = table[:, holder]
    a, b, r, s = np.moveaxis(row, -1, 0)
    offset = b.sum(axis=1) / 2
    transfer = np.stack((a - b, r, -s), axis=2).reshape(len(b), 6) / 2
    return offset, transfer


def aperture(table, bank):
    return table[:, SITES[bank]].sum(axis=1)


def forward(params, ap):
    # Each row holds EF and AB in that order.
    p = params.reshape(-1, 2, 3)
    w = p[:, :, 0]
    t = p[:, :, 1] + 1j * p[:, :, 2]
    a, b, r, s = np.moveaxis(ap, -1, 0)
    left = w @ a.T
    right = (1 - w) @ b.T
    z = (t @ (r + 1j * s).T) / right
    return view.point(z, 2 * left / right)


def infer(pair, ap):
    # Both likelihood normalizations divide out. Only the two locations
    # relative to the shared pure F ray enter the inverse.
    z, W = view.polar(pair)
    w = W[:, 0] / (2 + W[:, 0])
    t = -3j * (1 - w) * z[:, 0]
    a, b, r, s = ap[4, 0]
    assert np.array_equal(8 * ap[4, 1], [1, 1, 0, 1])
    trace = a * w + b * (1 - w) + 1 / 8
    right = 2 * trace / (2 + W[:, 1])
    v = 8 * (trace - right - a * w)
    d = -8j * (right * z[:, 1] - (r + 1j * s) * t)
    return np.column_stack([w, t.real, t.imag, v, d.real, d.imag])


def local(records, index):
    tag = ("DF", "CG")[index]
    p = np.array([view.positions(view.matrix(r[tag])) for r in records])
    if index:
        p = p[:, :, [1, 0, 2]]
        p[:, :, 1] *= -1
    return p - [1, 0, 0]


def distances(x):
    return np.linalg.norm(x[:, None] - x[None, :], axis=-1)


def run():
    raw = json.loads(FILE.read_bytes())
    assert raw["corner_sha256"] == digest(HERE / "colour_aperture.json")
    assert raw["mark_copies"] == view.COUNT
    records = raw["records"]
    ts = np.array(raw["presence_writes"])
    assert np.array_equal(ts, np.arange(3, 25))
    table = coefficients()
    base, design = presence(table, 4)
    g0, gmat = presence(table, 6)
    keep = np.isin(ts, E_WRITES)
    mats = [aperture(table, bank) for bank in range(2)]
    pairs = [local(records, i) for i in range(2)]
    # Instrument calibration is the registered transfer order. No raw
    # rate or tag from another team appears in either fit.
    fits = [infer(x, q) for x, q in zip(pairs, mats, strict=True)]
    # Only six of E's 22 writes are accessible at this point.
    e = np.array([r["E"] for r in records]) / raw["presence_copies"]
    mat = design[keep]
    assert np.all(mat[:3, 3:] == 0)
    late = np.linalg.solve(mat, (e[:, keep] - base[keep]).T).T
    fits.append(late)
    # A common phase and range convention for comparing the trajectories.
    span = 4 * view.clock()
    paths = [forward(fit, mats[0][[0, 4]]) for fit in fits]
    speeds = [(p[:, 1] - p[:, 0]) / span for p in paths]
    assert abs(paths[0] - pairs[0]).max() < 1e-10
    assert abs(forward(fits[1], mats[1][[0, 4]]) - pairs[1]).max() < 1e-10
    g = np.array([r["G"] for r in records]) / raw["presence_copies"]
    held = []
    for fit in fits:
        predicted = base + fit @ design.T
        other = g0 + fit @ gmat.T
        held.append(
            {
                "E_maximum": round(
                    float(abs(predicted[:, ~keep] - e[:, ~keep]).max()), 9
                ),
                "G_maximum": round(float(abs(other - g).max()), 9),
            }
        )
    # A model in which position alone propagates must give the same
    # results for the first four cases. Keep the measured separation.
    delta_e = np.ptp(e[:4], axis=0)
    delta_g = np.ptp(g[:4], axis=0)
    refs = []
    for bank, label in enumerate(("DF", "CG")):
        boxes = [cb.point(r[label][1], False) for r in records[:4]]
        starts = [cb.point(records[i][label][0], False) for i in (0, 4, 5, 6)]
        refs.append(
            {
                "initial": cb.det_box(starts).report(),
                "finish_at_same_start": cb.det_box(boxes).report(),
            }
        )
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "records_sha256": digest(FILE),
        "E_used": list(E_WRITES),
        "E_held_count": int((~keep).sum()) * len(records),
        "G_held_count": len(ts) * len(records),
        "coefficients": mat.tolist(),
        "diagonal_block_determinants": [
            round(float(np.linalg.det(m)), 13) for m in (mat[:3, :3], mat[3:, 3:])
        ],
        "interval": round(span, 10),
        "shared_positions_DF_CG_E": [p.round(9).tolist() for p in paths],
        "velocities_DF_CG_E": [v.round(9).tolist() for v in speeds],
        "position_discrepancy": [view.max_error(paths[0], p) for p in paths[1:]],
        "velocity_discrepancy": [view.max_error(speeds[0], v) for v in speeds[1:]],
        "independent_predictions": held,
        "maximum_initial_distance_first_four": round(
            float(distances(paths[0][:4, 0]).max()), 9
        ),
        "late_contrasts_E_G": [
            [int(ts[r.argmax()]), round(float(r.max()), 9)] for r in (delta_e, delta_g)
        ],
        "determinant_enclosures": refs,
        "independent_E_bound": kinematic_bounds.bound(raw, base, design, mats[0]),
        "simultaneous_risk_for_enclosures": 2
        * len(records)
        * 2
        * 2
        * 6
        * exp(-2 * view.COUNT * (float(cb.TOL) - 1e-9) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
