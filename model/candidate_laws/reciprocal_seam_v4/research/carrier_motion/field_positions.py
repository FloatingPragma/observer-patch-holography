"""Invert terminal field histograms without using a port or paired width.

The exterior panels receive separate pulses and launch identifiers.
The source ruler and independent colour calibration enter only at audit.
"""

import json
from itertools import permutations
from math import log, sqrt

import numpy as np

from . import strand_clock, transit_limits
from .registration import HERE, digest

PAIRS = np.array(list(permutations(range(5), 2)))
PLACES = ["ABCDE"[i] + "ABCDE"[j] for i, j in PAIRS]
# Internal seam prefixes produced by a parked unit carrier or either mark.
PREFIX = (np.arange(4)[None, :] >= np.arange(5)[:, None]).astype(int)
LOAD = np.arange(1, 5) - PREFIX[PAIRS[:, 0]] - 4 * PREFIX[PAIRS[:, 1]]
ROLES = ("P", "Q")
PANELS = {"P": "A_2", "Q": "E_3"}


def lattice(x, den, scale):
    # Quantized pilots. The denominators here are checked separately
    # from the recorded local face walk.
    val = np.rint(np.asarray(x) * scale / den).astype(int)
    if np.any(2 * abs(den * val - scale * np.asarray(x)) > scale):
        raise ValueError("Incompatible calibration")
    return val


def gram(cal, den):
    # Normalize the power in each of the four measured field channels
    # by its response to one elementary transfer. Sign reversal cancels.
    first = lattice(cal, den, 18)
    size = np.max(abs(first), axis=0)
    if not np.all(np.isin(size, [1, 2])):
        raise ValueError("Missing channel")
    twice = (first // size) @ first.T
    chart = (1 - PREFIX) @ twice @ (1 - PREFIX).T
    D = (np.diag(chart)[None, :] + np.diag(chart)[:, None] - 2 * chart) / 2
    return twice, D


def frame(D, keys):
    # A different local origin and three basis legs at each panel.
    o, *j = keys
    Gram = (D[:, o, None] + D[o, j] - D[:, j]) / 2
    basis = np.linalg.cholesky(Gram[j])
    x = np.linalg.solve(basis, Gram.T).T
    np.testing.assert_allclose(
        np.sum((x[:, None] - x) ** 2, axis=-1), D, atol=1e-12, rtol=0
    )
    return x


def predict(row, den, blank):
    # First write times 18, second write times 162. Only the first
    # tap at each receiver is used to decode the moving marks.
    first = lattice(row["calibration"][0], den, 18)
    second = lattice(np.array(row["calibration"][1])[:, 0], den, 162)
    table = (LOAD - blank) @ second
    if len(np.unique(table)) < len(PAIRS):
        raise ValueError("Unresolved settings")
    observed = (LOAD - blank) @ first
    counts = [len(np.unique(v)) for v in observed.T]
    assert max(counts) < 20
    return table, counts


def invert(hist, table, den):
    y = np.zeros(len(PAIRS), dtype=int)
    for label, n in hist:
        hit = np.flatnonzero(2 * abs(label * 162 - table * den) <= 162)
        if len(hit) != 1:
            raise ValueError("Off-calibration reading")
        y[hit.item()] += n
    return y


def clock(reference, home, labels):
    k = PANELS[home]
    data = reference["panels"][k]
    panel = {
        "origin": data["origin"],
        "records": {t: data["records"][t] for t in labels},
    }
    stamps = strand_clock.decode(panel, reference["angles"], reference["gap"])
    sequence = sorted(labels, key=lambda t: stamps[t]["interval"][0])
    times = np.array([stamps[t]["interval"] for t in sequence])
    if np.min(times[1:, 0] - times[:-1, 1]) <= 0:
        raise ValueError("Phase ambiguity")
    return sequence, times


def classify(p, eps):
    a, b = PAIRS.T
    masks = np.array(
        [
            (a == 0) | (b == 0),
            (a == 4) | (b == 4),
            ((a == 0) & (b == 4)) | ((a == 4) & (b == 0)),
            (a == 0) | (b == 4),
            (b == 0) | (a == 4),
        ]
    )
    A, E, both, left, right = masks @ p.T
    height = max(A) + max(E) - 1
    q = max(both)
    # At the maximizing AE date the remaining records already split
    # into A-only and E-only. Use the same two groups at every date.
    index = int(both.argmax())
    assert q - eps > height + 2 * eps and index == 2
    assert A[index] - eps > max(np.delete(A, index)) + eps
    assert E[index] - eps > max(np.delete(E, index)) + eps
    # To attain the lower bound, fill those fixed groups with the
    # indicated A-only or E-only records, putting any excess in AE.
    assert max(left.max(), right.max()) + eps < 0.5
    return {
        "has_A": A.tolist(),
        "has_E": E.tolist(),
        "both": both.tolist(),
        "common_plane_failure": [float(q - eps), float(q + eps)],
        "upper_A_or_lower_E": left.tolist(),
        "upper_E_or_lower_A": right.tolist(),
        "separate_plane_budget": float(0.5 - max(left.max(), right.max()) - eps),
    }


def recover(row, home, den, blank, reference, N, eps):
    H, D = gram(row["calibration"][0], den)
    keys = [0, 1, 2, 4] if home == "P" else [4, 3, 1, 0]
    x = frame(D, keys)
    table, early = predict(row, den, blank)
    names, times = clock(reference, home, list(row["terminal"]))
    y = np.array([invert(row["terminal"][tag], table, den) for tag in names])
    assert (y.sum(1) == N).all()
    p = y / N
    a, b = [p @ x[z] for z in PAIRS.T]
    tracks = np.stack([a, b, a - b])
    error = np.linalg.norm(np.ptp(x, axis=0)) * eps * np.array([1, 1, 2])
    sv = np.linalg.svd(tracks[:, 1:] - tracks[:, :1], compute_uv=False)
    floor = sv[:, -1] - 2 * sqrt(3) * error
    assert np.all(floor > 0)
    gaps = times[1:] - times[:-1, ::-1]
    velocity = np.diff(tracks, axis=1) / gaps.mean(axis=1)[None, :, None]
    bounds = (
        np.linalg.norm(np.diff(tracks, axis=1), axis=-1)[..., None]
        + 2 * error[:, None, None] * np.array([-1, 1])
    ) / gaps[None, :, ::-1]
    return {
        "clock_tags": names,
        "phase_intervals": times.tolist(),
        "unit_response_twice": H.tolist(),
        "squared_distances": D.tolist(),
        "references": ["ABCDE"[j] for j in keys],
        "positions": x.tolist(),
        "first_resolved_counts": early,
        "two_codes": table.tolist(),
        "minimum_gap": float(np.min(np.diff(np.sort(table))) / 162),
        "frequencies": p.tolist(),
        "mean_positions": tracks.tolist(),
        "position_errors": error.tolist(),
        "small_singular": sv[:, -1].tolist(),
        "singular_lower": floor.tolist(),
        "velocity": velocity.tolist(),
        "speed_bounds": bounds.tolist(),
        "planes": classify(p, eps),
    }


def reconcile(p, q, eps):
    x, y = [np.array(r["positions"]) for r in [p, q]]
    # Four matched positions ABC E, withhold D.
    X, Y = [(z - z[0])[[1, 2, 4]] for z in (x, y)]
    U = np.linalg.solve(X, Y)
    shift = y[0] - x[0] @ U
    np.testing.assert_allclose(U.T @ U, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(x @ U + shift, y, atol=1e-12)
    a, b = [np.asarray(r["phase_intervals"]) for r in [p, q]]
    times = np.column_stack(
        [np.maximum(a[:, 0], b[:, 0]), np.minimum(a[:, 1], b[:, 1])]
    )
    assert np.all(times[:, 1] >= times[:, 0])
    delta = np.array(p["mean_positions"]) @ U - np.array(q["mean_positions"])
    delta[:2] += shift
    err = np.array(p["position_errors"]) + np.array(q["position_errors"])
    assert np.all(np.linalg.norm(delta, axis=-1) <= err[:, None])
    dv = np.linalg.norm(np.diff(delta, axis=1), axis=-1) / np.diff(times.mean(axis=1))
    prob_gap = abs(np.array(p["frequencies"]) - q["frequencies"]).max()
    assert prob_gap < 2 * eps
    return {
        "orthogonal": U.tolist(),
        "translation": shift.tolist(),
        "times": times.tolist(),
        "held_D_residual": float(np.linalg.norm(x[3] @ U + shift - y[3])),
        "max_frequency_difference": float(prob_gap),
        "max_position_difference": float(np.linalg.norm(delta, axis=-1).max()),
        "max_velocity_difference_at_common_midpoints": float(dv.max()),
    }


def make():
    path = HERE / "strand_signs.json"
    read = json.loads(path.read_bytes())
    ref = HERE / "strand_clock.json"
    assert digest(ref) == read["clock"] and read["chart"] == digest(
        HERE / "strand_chart.json"
    )
    clocks = json.loads(ref.read_bytes())
    assert clocks["source"]["manifest_sha256"] == read["manifest_sha256"]
    # Two panels, four stops. At each, 20 bin probabilities, 5 event
    # totals and 6 individual normalized coordinate means.
    N = read["shots"]
    m = 2 * 4 * (20 + 5 + 6)
    eps = sqrt(log(2 * m / 0.001) / (2 * N)) + 1e-11
    den = read["bins"]
    panels = {
        h: recover(
            read["panels"][h], h, den, np.array(read["baseline"]), clocks, N, eps
        )
        for h in ROLES
    }
    common = reconcile(panels["P"], panels["Q"], eps)
    # Open independent contact data and the port survey only here.
    local = lattice(read["held_source_shifts"], den, 18)
    for r in panels.values():
        np.testing.assert_array_equal(local, r["unit_response_twice"])
    pilot = json.loads((HERE / "native_echo.json").read_bytes())["trials"]["changed"]
    T = np.array(pilot["readings"]["A"]["calibrated"]["steps"])
    # BC and CD agree in every field comparison while their two
    # colour-pilot differences are separated.
    assert np.all(local[1] == local[2])
    d = float(np.linalg.norm(T[1] - T[2]))
    assert d > 1
    assert transit_limits.compare(transit_limits.control()) == 120
    return {
        "source": {k: read[k] for k in ["release", "run", "manifest_sha256", "seed"]},
        "guide": pilot["guide"],
        "inputs": {
            n: digest(HERE / n)
            for n in [
                "strand_chart.json",
                "strand_signs.json",
                "strand_clock.json",
                "native_echo.json",
            ]
        },
        "shots": N,
        "events": m,
        "eps": eps,
        "failure": 0.001,
        "clock_failure": clocks["simultaneous_failure_bound"],
        "roles": list(PLACES),
        "panels": panels,
        "matching": common,
        "pilot_step_mismatch": d,
        "scope": "2a to 2b. Exterior electric bins after holding material. Unit source response as a ruler. The clock uses matched replicas under the role map. No flight-speed identification.",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
