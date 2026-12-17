"""Recover a common spatial ruler from two planar readings at a time.

At the first home use only timed products to four references. The fifth
column and later lag are tests. The second home uses electric increments.
"""

import json
from math import sqrt

import numpy as np

from . import destinations as dest
from .registration import HERE, digest

INPUT = HERE / "pair_optics_source.json"
TOL = 1e-12
METRIC = 2e-9
LAGS = (16, 32)
WIDTH = 16


def range2(z, h):
    # z is the complex return divided by the simultaneous return.
    s = complex(-h * h, 2 * h * WIDTH)
    if np.min(abs(z)) < 0.199:
        raise ValueError("No gain")
    w = z**-2
    b = (1 - w.real + s.real * w.imag / s.imag) / abs(s) ** 2
    if np.min(b) <= 0:
        raise ValueError("Incompatible response")
    d = w.imag / (2 * b * s.imag) - s.real - WIDTH**2
    # Uniform propagated bound for the first inversion at its input gain.
    dw = 2 * TOL / (abs(z) - TOL) ** 3
    db = dw / (abs(s) * s.imag)
    if np.min(b - db) <= 0:
        raise ValueError("Poorly resolved")
    err = (dw / (2 * s.imag) + abs(d + WIDTH**2 + s.real) * db) / (b - db)
    return d, err, b


def frame(d, indices):
    # Coordinates in the positive square root frame of the three baselines.
    m = d[indices, :4]
    if abs(m - m.T).max() > 2 * METRIC or abs(np.diag(m)).max() > METRIC:
        raise ValueError("Reciprocity")
    base = m[0, 1:]
    G = (base[:, None] + base[None, :] - (m[1:, 1:] + m[1:, 1:].T) / 2) / 2
    values, U = np.linalg.eigh(G)
    lower = min(values) - 4.5 * METRIC
    if lower <= 0:
        raise ValueError("Plane")
    gram = (d[:, :1] + base - d[:, 1:4]) / 2
    xyz = gram @ ((U / np.sqrt(values)) @ U.T)
    residual = abs(d[:, 0] - (xyz**2).sum(axis=1)).max()
    # Bound on coordinate discrepancy and the unobserved perpendicular.
    size = np.linalg.norm(xyz, axis=1).max()
    root = sqrt(lower)
    err = (1.5 * sqrt(3) * METRIC + 4.5 * METRIC * size / (2 * root)) / root
    orth = sqrt(METRIC + residual + err * (2 * size + err))
    if residual > METRIC * 100:
        raise ValueError("Outside calibration")
    return xyz, {
        "gram": G.tolist(),
        "minimum_eigenvalue_lower": float(lower),
        "max_norm": float(size),
        "squared_residual": float(residual),
        "projection_error": float(err),
        "orthogonal_allowance": float(orth),
    }


def optics(records):
    if tuple(records["marks"][1:]) != LAGS or records["width"] != WIDTH:
        raise ValueError("Clock branch")
    book = np.array(records["ratios"]) / records["digits"]
    table = np.array(records["columns"])
    # Do not use the later measurement, fifth receiver column or reversal.
    first = book[table[:, :4], :2]
    d, err, b = range2(first[:, :, 0] + 1j * first[:, :, 1], LAGS[0])
    if np.max(err) > METRIC:
        raise ValueError("Resolution")
    idx = np.array([records["ids"].index(j) for j in records["refs"]])
    xyz, fit = frame(d, idx[:4])
    fit.update({"raw_square_radius": float(err.max()), "pilot_min": float(b.min())})
    return xyz, fit, idx


def electric(ids):
    source, data, r = dest.read()
    board = dest.aligned.patch(data)
    names = board[0]
    # Use the other home, its polarizations and signed arrival records.
    chart = dest.chart(board, dest.depth.SECOND, dest.ends.calibration()[1], True)
    rows = r["reports"]
    signs = np.array([rows[j][2] for j in ids[1:]])
    if np.any(signs[:, :, 2] != -signs[:, :, 3]) or np.any(abs(signs[:, :, 2]) != 1):
        raise ValueError("Contact signs")
    to = np.where(signs[:, :, 2] > 0, signs[:, :, 0], signs[:, :, 1])
    locations = np.vstack((r["reports"][0][1], to))
    q = np.searchsorted(names, locations)
    assert np.array_equal(names[q], locations)
    pos = chart[q]
    assert abs(np.diff(pos[:, :, [0, 2]], axis=1)).max() < 1e-10
    centres = np.column_stack(
        (pos[:, :, :2].mean(axis=1), abs(pos[:, 0, 1] - pos[:, 1, 1]) / 2)
    )
    parent = np.array([row[0] for row in rows])
    prior = parent[parent[ids[1:]]]
    old = np.searchsorted(ids, prior)
    assert np.array_equal(np.asarray(ids)[old], prior)
    return centres, old, source


def align(xyz, second, idx, parents):
    # Fix the optical length using only the first baseline. The three
    # common directions orient the second frame. No scale per axis.
    i, j, k, l = idx[:4]
    scale = np.linalg.norm(second[j] - second[i]) / np.linalg.norm(xyz[j] - xyz[i])
    u, _, v = np.linalg.svd(second[[j, k, l]] - second[i])
    axes = u @ v
    back = (second - second[i]) @ axes.T / scale
    err = xyz - back
    worst = np.linalg.norm(err, axis=1).max()
    speed = np.linalg.norm(err[1:] - err[parents], axis=1).max() / 2
    if worst > 1e-5:
        raise ValueError("Separate rulers")
    return {
        "material_units_per_field_unit": float(scale),
        "second_origin": second[i].tolist(),
        "second_orientation": axes.tolist(),
        "largest_position_discrepancy": float(worst),
        "largest_velocity_discrepancy_per_booking": float(speed),
        "max_dimensionless_steps": np.abs(xyz).max(axis=0).tolist(),
    }


def held(data, xyz, idx):
    table = np.array(data["columns"])
    readings = np.array(data["ratios"]) / data["digits"]
    pulse = readings[:, 0] + 1j * readings[:, 1]
    lag = readings[:, 2] + 1j * readings[:, 3]
    d, err, _ = range2(pulse[table[:, 4]], LAGS[0])
    df, _, _ = range2(pulse[data["reverse_last"]], LAGS[0])
    shift = xyz[:, None, :] - xyz[idx]
    dist = (shift**2).sum(axis=-1)
    error = abs(d - dist[:, 4])
    # A fixed calibrated transverse axis identifies the two signed
    # endpoint comparisons. The fourth reference orients half-separation.
    u = 2 * shift[:, :, 1] * shift[:, :, 2]

    def predict(h):
        s = complex(WIDTH, h) ** 2
        return np.sqrt((WIDTH**2 + dist - u) / (s + dist - u)) * np.sqrt(
            (WIDTH**2 + dist + u) / (s + dist + u)
        )

    def control(x):
        return float(abs(lag[table] - x).max())

    result = {
        "fifth_distance_error": float(error.max()),
        "fifth_radius": float(err.max()),
        "least_effect_of_reversing_one_pair": float((df - d).min()),
        "fifth_phase_error": float(
            abs(pulse[table[:, 4]] - predict(LAGS[0])[:, 4]).max()
        ),
        "later_complex_error": control(predict(LAGS[1])),
        "one_bulk_pulse_error": control(
            (WIDTH**2 + dist) / (complex(WIDTH, LAGS[1]) ** 2 + dist)
        ),
        "tests_at_later_lag": int(dist.size),
        "coincident_fronts": int((abs(u) < 1e-6).sum()),
        "removed_axis": [float((shift[:, :, j] ** 2).max()) for j in range(3)],
    }
    if (
        max(
            result["later_complex_error"],
            result["fifth_phase_error"],
            result["fifth_distance_error"],
        )
        > 1e-5
    ):
        raise ValueError("Held field")
    return result


SHARE = HERE / "pair_share_source.json"


def balance(data, xyz, idx, raw):
    assert raw["bookings_sha256"] == data["bookings_sha256"]
    assert raw["offset_sha256"] == data["offset_sha256"]
    assert raw["marks"] == [0, LAGS[1]] and raw["width"] == WIDTH
    where = np.searchsorted(data["ids"], raw["report"])
    assert np.array_equal(np.array(data["ids"])[where], raw["report"])
    diff = xyz[where] - xyz[idx[-1]]
    cross = 2 * diff[:, 1] * diff[:, 2]
    d = (diff**2).sum(axis=1)
    start = WIDTH**2
    stop = complex(WIDTH, LAGS[1]) ** 2

    def ideal(x):
        return (start + x) / (stop + x)

    ratio = (
        np.array(data["ratios"])[np.array(data["columns"])[where, -1], 2:]
        / data["digits"]
    )
    ref = ratio[:, 0] + 1j * ratio[:, 1]
    result = []
    for (centre, eps), row in zip(raw["bands"], raw["readings"], strict=True):
        signals = np.asarray(row)
        z = (signals[:, 0] + 1j * signals[:, 1]) / raw["digits"]
        # u is the momentum fraction excess on the lower leg, hence
        # positive u has the negative cross term in this convention.
        x = d - centre * cross
        error = abs(z - ideal(d))
        result.append(
            {
                "centre": centre,
                "half_width": eps,
                "max_single_range_error": float(error.max()),
                "max_target_for_this_centre": float(abs(z - ideal(x)).max()),
                "max_unrestricted_error": float(abs(z - ref).max()),
                "above_one_part_in_a_million": int(np.sum(error > 1e-6)),
            }
        )
    if (
        result[0]["max_unrestricted_error"] > 1e-11
        or result[-1]["max_target_for_this_centre"] > 1e-6
    ):
        raise ValueError("Wrong leg convention")
    return result


def make():
    data = json.loads(INPUT.read_bytes())
    xyz, fit, idx = optics(data)
    readings = held(data, xyz, idx)
    ids = data["ids"]
    other, past, source = electric(ids)
    assert data["manifest_sha256"] == source["manifest_sha256"]
    match = align(xyz, other, idx, past)
    return {
        "manifest_sha256": source["manifest_sha256"],
        "input_sha256": digest(INPUT),
        "domain": "Planar field calculation at two named sightings, compared with signed bookings on the registered patch. Ages of bookings are separate from optical lags.",
        "count": len(ids),
        "secants": len(past),
        "fit": fit,
        "transformation": match,
        "checks": readings,
        "momentum_filters": balance(data, xyz, idx, json.loads(SHARE.read_bytes())),
        "filtered_sha256": digest(SHARE),
        "selected": [
            {"report": j, "xyz": xyz[ids.index(j)].tolist()}
            for j in [*data["refs"], 42, 34]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
