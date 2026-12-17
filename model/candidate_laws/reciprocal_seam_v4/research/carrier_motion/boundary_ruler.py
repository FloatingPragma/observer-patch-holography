"""A ruler made from end measurements of signed colour response.

Drop arrival times and all port orientations. Compare every balanced
unit input that registers at each junction without exceeding unit drop.
"""

import argparse
import json
from fractions import Fraction
from itertools import combinations, product

import numpy as np

from . import pilot_motion, pilot_reader, pilot_space, ruler_source
from .registration import HERE, digest

WIDTHS = (25, 25, 36, 36)
GAIN = sum(k - 1 for k in WIDTHS) // 2
FORECAST = HERE / "boundary_forecast.json"
COUNTS = HERE / "boundary_counts.json"
ERROR = 0.005
BANKS = {"ABCDEFG": "AFEG", "ABCDEFGHI": "AFEHI"}


def contrasts(table):
    """Integer common reference for the difference of two differences."""
    x = table - table[:1]
    x = x - x[:, :1]
    v = np.rint(x).astype(int)
    if np.max(abs(x - v)) > 4 * ERROR:
        raise ValueError("Unresolved difference of end responses")
    return v


def signals(table, names, ends):
    """The measured spread, not a site list, determines adjacency."""
    v = contrasts(table)
    spread = np.ptp(v[:, :, None] - v[:, None, :], axis=0)
    graph = (spread == 1).astype(int)
    degree = graph.sum(axis=1)
    leaves = {i for i, k in zip(names, degree, strict=True) if k == 1}
    if (
        leaves != set(ends)
        or np.any((degree < 1) | (degree > 3))
        or degree.sum() != 2 * (len(names) - 1)
    ):
        raise ValueError("Unresolved tree or missing terminals")
    # Check all inferred path lengths and the current balance.
    length = np.where(graph, 1, len(names))
    np.fill_diagonal(length, 0)
    for i in range(len(names)):
        length = np.minimum(length, length[:, i, None] + length[i, None, :])
    if not np.array_equal(spread, length):
        raise ValueError("The measured spread fails the path test")
    sources = np.eye(len(names), dtype=int)[[names.index(e) for e in ends]]
    if not np.array_equal(v @ (np.diag(degree) - graph), sources - sources[:1]):
        raise ValueError("The observed drops fail the injection test")
    accepted = []
    quiet = []
    overload = []
    for b in product((-1, 0, 1), repeat=len(ends)):
        if sum(b) or not any(b):
            continue
        y = np.array(b) @ v
        load = abs(y[:, None] - y[None]) * graph
        if np.max(load) > 1:
            overload.append(b)
        elif np.min(load.sum(axis=0)[degree == 3]) == 0:
            quiet.append(b)
        else:
            accepted.append(b)
    return spread, np.array(accepted), np.array(quiet), np.array(overload)


def squared(values, weight):
    d = values[:, None, :] - values[None, :, :]
    return np.sum(d * d, axis=-1) / weight


def response(table, names, ends):
    spread, b, quiet, over = signals(table, names, ends)
    v = (b @ contrasts(table)).T
    v -= v[names.index("C")].copy()
    contact = spread == 1
    weight = int(np.max(squared(v, 1)[contact]))
    assert weight * 3 == 2 * len(b)
    d = squared(v, weight)
    assert np.all(d[contact] == 1)
    assert np.all(4 * d == np.round(4 * d))
    used = [names.index(i) for i in ends]
    raw = table.T @ b.T / np.sqrt(weight)
    gram = v[used][1:] - v[used][0]
    gram = gram @ gram.T / weight
    included = np.r_[b, quiet]
    any_load = (included @ contrasts(table)).T
    extra = squared(any_load, 1)
    i, j = names.index("B"), names.index("C")
    return (
        b,
        weight,
        {
            "ends": ends,
            "spread": spread.tolist(),
            "passed": b.tolist(),
            "silent": quiet.tolist(),
            "overload": over.tolist(),
            "profiles": v.tolist(),
            "squared_ranges": d.tolist(),
            "end_gram": gram.tolist(),
            "unrounded_max_distance_error": float(
                abs(np.sqrt(squared(raw, 1)) - np.sqrt(d)).max()
            ),
            "silent_added_squared_ranges": (extra / extra[i, j]).tolist(),
        },
    )


def local():
    """B's colour-2 comparisons only. The forecast concerns colour 3."""
    t = pilot_reader.read()
    i = pilot_reader.NAMES.index("B")
    n = t["attempts"]
    obs = pilot_reader.contrasts(np.array(t["calibration"])[:, i], n)
    u, _, _ = pilot_reader.recover(obs, i)
    z = pilot_reader.integrated(u)
    pilot = pilot_reader.contrasts(np.array(t["queries"])[:, :, i], n)
    start, _, pred = pilot_motion.solve(u, pilot, i)
    return z, start["inputs"], pred[32:45].transpose(2, 0, 1)


def freeze():
    z, launch, p = local()
    ends = pilot_space.OUT
    tab = -z[ends].imag / 98
    names = pilot_reader.NAMES
    _, _, chart = response(tab, names, BANKS[names])
    return {
        "source_sha256": digest(ruler_source.FILE),
        "pilot_sha256": digest(pilot_reader.FILE),
        "source_order": names,
        "receivers": BANKS[names],
        "clock_widths": list(WIDTHS),
        "starts": launch,
        "repeat_numbers": list(range(32, 45)),
        "terminal_columns_times_98": (-z[ends].imag).astype(int).tolist(),
        "grid": 10**8,
        "mean_response": np.rint((p @ tab.T) * 10**8).astype(int).tolist(),
        "profile": chart["profiles"],
        "squared_ranges": chart["squared_ranges"],
    }


def tail_certificate(names, order):
    """Exact bound on the bias of the finite random stop. No inverse for
    unknown signals enters the estimate of a location.
    """
    n = len(names)
    u = np.eye(n, dtype=complex)
    for i, j in order:
        if i in names and j in names:
            a, b = names.index(i), names.index(j)
            z = (1 + 1j) * (u[a] - u[b]) / 2
            u[a] -= z
            u[b] += z
    # Verify the inverse on the complement of constants in both orders.
    g = 2 * n * n
    m = 32  # Both repeats use at most five layers.
    step = m * (np.eye(n) - u)
    assert np.array_equal(step, np.round(step))
    l = np.rint(g * (np.linalg.inv(np.eye(n) - u + 1 / n) - 1 / n))
    assert abs(l).max() < 1000 and not l.sum(0).any() and not l.sum(1).any()
    for result in [l @ step, step @ l]:
        assert np.array_equal(result, 2 * n * m * (n * np.eye(n) - 1))

    def block(a):
        return pilot_reader.as_real(a).astype(int).astype(object)

    # Double real form, with a denominator carried separately.
    v = block(m * u)
    t = block(l)
    den = g
    for k in WIDTHS:
        a = t.copy()
        for j in range(1, k):
            a = v @ a + m**j * t
        t = a
        den *= k * m ** (k - 1)
    frob_sq = sum(int(r) ** 2 for r in t.flat) // 2
    assert frob_sq * 4000**2 < den**2
    return -l.imag / g


def reader(counts, shots):
    x = np.array(counts) / shots
    return GAIN * (x[..., 0] - x[..., 1]) / np.sqrt((5 + np.sqrt(5)) / 10)


def axes(p, labels, origin, other):
    """Only identified end positions enter an orientation."""
    idx = [pilot_reader.NAMES.index(i) for i in labels]
    base = p[idx[1:]] - p[idx[0]]
    frame = base.T @ np.linalg.inv(np.linalg.cholesky(base @ base.T).T)
    assert np.allclose(frame.T @ frame, np.eye(3))
    return [(v - p[pilot_reader.NAMES.index(origin)]) @ frame for v in (p, other)]


def moving(unknown, measured, b, weight, chart, frozen):
    """Recover moving means from four untimed totals, keeping the entrance
    names and the seven hidden launch ages out of that calculation.
    """
    estimate = (unknown - measured[:, 2]) @ b.T / np.sqrt(weight)
    predicted = np.array(frozen["mean_response"]) / frozen["grid"]
    known = predicted @ b.T / np.sqrt(weight)
    error = float(np.max(abs(unknown - predicted)))
    assert error < ERROR
    # Each team uses its own C reference before changing local frames.
    ref = np.array(frozen["terminal_columns_times_98"])[:, 2] / 98
    shift = ref @ b.T / np.sqrt(weight)
    p = np.array(chart["profiles"]) / np.sqrt(weight)
    x, v = axes(p, "AFEG", "A", estimate)
    y, w = axes(
        np.array(frozen["profile"]) / np.sqrt(weight), "GEFA", "B", known - shift
    )
    ids = pilot_space.OUT
    a, c = x[ids], y[ids]
    rot = np.linalg.solve(a[1:] - a[0], c[1:] - c[0])
    offset = c[0] - a[0] @ rot
    assert np.max(abs(rot.T @ rot - np.eye(3))) < 1e-12
    assert np.max(abs(x @ rot + offset - y)) < 1e-12
    delta = v @ rot + offset - w
    s = np.linalg.svd(v - v.mean(axis=1, keepdims=True), compute_uv=False)
    unit = ERROR * 4 * np.sqrt(3 / 2)
    assert s[:, 2].min() > np.sqrt(13) * unit
    return {
        "max_response_error": error,
        "max_position_error": float(np.linalg.norm(delta, axis=-1).max()),
        "max_velocity_error_per_write": float(
            np.linalg.norm(np.diff(delta, axis=1) / 4, axis=-1).max()
        ),
        "third_singular_values": s[:, 2].tolist(),
        "third_error_bound": float(np.sqrt(13) * unit),
        "origins": ["A", "B"],
        "rotation": rot.tolist(),
        "translation": offset.tolist(),
        "first_track": v[0].tolist(),
        "velocities": (np.diff(v[0], axis=0) / 4).tolist(),
    }


def mirrors(chart, raw, b):
    # Test equality in the full comparison and both signs for the
    # isometry between the two three-dimensional restrictions.
    v = np.array(chart["profiles"])
    u, h, k, g = axes4 = np.array(
        [v[i] - v[j] for i, j in [(3, 1), (0, 5), (4, 6), (7, 8)]]
    )
    assert np.array_equal(axes4 @ axes4.T, np.diag([64, 48, 48, 48]))
    assert np.array_equal(2 * (v[7] + v[8]), 6 * v[6] - 2 * v[3])
    gram = axes4 @ axes4.T / 64
    assert np.all(abs(h) > 0) and np.all(abs(g) > 0)
    rawv = (b @ raw).T
    gap = abs(abs(rawv[0] - rawv[5]) - abs(rawv[7] - rawv[8]))
    split = abs(h) != abs(g)
    bound = float(abs(h) @ abs(g) / (h @ h))
    assert np.all(gap[split] > 0.9)
    # The overlap is BCDEG. Aligning its plane gives precisely two
    # placements of the last pair in an ambient three-space.
    u, h, k = np.diag([1, np.sqrt(0.75), np.sqrt(0.75)])
    first = np.array(
        [-1.5 * u + h, -u, 0 * u, u, 1.5 * u + k, -1.5 * u - h, 1.5 * u - k]
    )
    mid = (3 * first[6] - first[3]) / 2
    matches = []
    for sign in (1, -1):
        x = np.vstack((first, mid + sign * h, mid - sign * h))
        matches.append(squared(x, 1))
    d = np.array(chart["squared_ranges"])
    for m in matches:
        for i in [list(range(7)), [1, 2, 3, 4, 6, 7, 8]]:
            assert np.allclose(d[np.ix_(i, i)], m[np.ix_(i, i)])
    assert np.allclose(np.mean(matches, axis=0), d)
    return {
        "orthogonal_gram": gram.tolist(),
        "square_AH_AI": [a[0, [7, 8]].tolist() for a in matches],
        "unequal_splits": int(split.sum()),
        "raw_minimum_gap_on_unequal": float(gap[split].min()),
        "max_profile_correlation": bound,
    }


def compare_times(d, times, names):
    mismatches = []
    count = 0
    for i in names:
        for j, k in combinations(names.replace(i, ""), 2):
            a, b, c = map(names.index, (i, j, k))
            if np.sign(d[a][b] - d[a][c]) != np.sign(times[i + j] - times[i + k]):
                mismatches.append(i + j + k)
            count += 1
    return {"count": count, "disagree": mismatches}


def larger(tests, names, b, weight, chart, shots):
    # Assess motion without passing any coordinates, launch label
    # or target shape into the receiver.
    scores = reader(tests["from_A_0_to_20"], shots) @ b.T / np.sqrt(weight)
    sv = np.linalg.svd(scores - scores.mean(axis=0), compute_uv=False)
    allowance = ERROR * 4 * np.sqrt(1.5 * len(scores))
    assert sv[3] > allowance and sv[4] < allowance
    onset = {}
    chances = []
    for pair, hits in tests["last_visits"].items():
        p = list(map(Fraction, hits))
        assert len(p) == 8 and sum(p) == 1
        t = next(i for i, x in enumerate(p[:-1]) if x)
        onset[pair] = t
        chances.append(p[t])
    return {
        "first": onset,
        "minimum_front_probability": str(min(chances)),
        "order_check": compare_times(chart["squared_ranges"], onset, names),
        "centred_mean_singular_values": sv[:5].tolist(),
        "motion_error_bound": float(allowance),
    }


def run():
    original = ruler_source.read()
    order = ruler_source.check(original)
    data = json.loads(COUNTS.read_bytes())
    frozen = json.loads(FORECAST.read_bytes())
    for k in ("release", "run", "seed", "manifest_sha256"):
        assert original[k] == data[k]
    assert (
        digest(ruler_source.FILE)
        == data["registration_sha256"]
        == frozen["source_sha256"]
    )
    assert digest(FORECAST) == data["forecast_sha256"]
    assert list(data["sites"].values()) == original["names"]
    assert data["widths"] == list(WIDTHS) and data["mark"] == 3 and data["port"] == 2
    shots = data["attempts_per_sign"]
    assert shots == 2**34
    surveys = {}
    comparisons = 0
    motion = None
    old = json.loads((HERE / "range_order.json").read_bytes())
    assert data["manifest_sha256"] == old["manifest_sha256"] and all(
        data["sites"][i] == k for i, k in old["sites"].items()
    )
    for names, ends in BANKS.items():
        tests = data["apertures"][names]
        assert tests["receivers"] == ends
        measured = reader(tests["yes"], shots)
        null = reader(tests["random_sign_yes"], shots)
        comparisons += measured.size + null.size
        assert np.max(abs(null)) < ERROR
        b, weight, chart = response(measured, names, ends)
        target = tail_certificate(names, order)[[names.index(i) for i in ends]]
        chart["max_response_error"] = float(abs(measured - target).max())
        chart["control_max"] = float(abs(null).max())
        assert chart["max_response_error"] < ERROR
        if len(names) == 7:
            hidden = reader(tests["unknown_yes"], shots)
            comparisons += hidden.size
            motion = moving(hidden, measured, b, weight, chart, frozen)
            assert frozen["profile"] == chart["profiles"]
            assert frozen["squared_ranges"] == chart["squared_ranges"]
            times = {
                s[:2]: next(i for i, x in enumerate(rec["counts"]) if x)
                for s, rec in old["trials"]["last"].items()
                if len(s) == 3
            }
            chart["order_check"] = compare_times(chart["squared_ranges"], times, names)
        else:
            chart["mirror_check"] = mirrors(chart, measured, b)
            chart.update(larger(tests, names, b, weight, chart, shots))
            comparisons += np.size(tests["from_A_0_to_20"]) // 2
            assert np.array_equal(
                np.array(chart["squared_ranges"])[:7, :7], frozen["squared_ranges"]
            )
        surveys[names] = chart
    risk = float(2 * comparisons * np.exp(-shots * 0.7236 * (0.0047 / GAIN) ** 2))
    return {
        "manifest_sha256": original["manifest_sha256"],
        "input_sha256": digest(COUNTS),
        "order_control_sha256": digest(HERE / "range_order.json"),
        "forecast_sha256": digest(FORECAST),
        "comparisons": comparisons,
        "sampling_risk": risk,
        "surveys": surveys,
        "motion": motion,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--forecast", action="store_true")
    print(json.dumps(freeze() if parser.parse_args().forecast else run(), indent=1))
