"""A pooled current direction and three relative material lengths.

Read terminal Weyl signs before opening the destination frequencies.
Coordinates never enter the length fit. Use the reciprocal cross panels to
test the one remaining loop and the archive only in the scale control.
"""

import json
from collections import Counter
from fractions import Fraction as F
from math import exp

import networkx as nx
import numpy as np

from . import compass_map, wave_source
from .contrast_bounds import ONE, ZERO, Bounds, ball
from .registration import HERE, digest

RAW = HERE / "arm_lengths_signs.json"
AXES = HERE / "local_axes.json"
CHART = HERE / "phase_chart.json"
COMPASS = HERE / "compass_signals.json"
N = 2**52
EPS = F(8, 10**8)
QUADRATURE = F(3, 10**9)
THETA = F(1, 32)
A = (F(3, 2), F(-3, 5), F(1, 10))
PIN = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"


def read(path):
    return json.loads(path.read_bytes())


def point(x):
    z = F(x)
    return Bounds(z, z)


def width(x):
    return float(x.hi - x.lo)


def absmax(x):
    return float(max(abs(x.lo), abs(x.hi)))


def centre(x):
    return float((x.hi + x.lo) / 2)


def gap(x, y):
    return float(max(0, x.lo - y.hi, y.lo - x.hi))


def translate(a, b):
    return "".join(sorted(a + b))


def freq(count):
    assert 0 <= count <= N
    return ball(F(count, N), EPS)


def sign(count):
    return point(2) * freq(count) - ONE


def half_sine(x):
    # Alternating series. Use rational endpoints even in detector gain.
    assert 0 < x < F(1, 16)
    t = x - x**3 / 6
    return Bounds(t + x**5 / 120 - x**7 / 5040, t + x**5 / 120)


def flux(rows, *, positive=True):
    if len(rows) != 3:
        raise ValueError("Three detector harmonics required")
    force = ZERO
    remainder = ONE
    for k, (a, (quiet, unknown, base)) in enumerate(zip(A, rows, strict=True), 1):
        gain = point(2) * half_sine(k * THETA / 2)
        force = force + point(a) * (sign(quiet) - sign(unknown)) / gain
        remainder = remainder - point(a) * sign(base)
    if remainder.hi < 0:
        raise ValueError("Negative quiet remainder")
    result = force + Bounds(F(0), remainder.hi)
    if positive and result.lo <= 0:
        raise ValueError("No resolved outward signal")
    return result, float(remainder.hi)


def readings(record):
    result = {i: flux(rows) for i, rows in record["spectra"].items()}
    return {i: x for i, (x, _) in result.items()}, max(u for _, u in result.values())


def terminals(a, record):
    arrivals = record["arrivals"]
    assert sum(arrivals.values()) == N
    return {x: freq(z) for x, z in arrivals.items() if x != a}


def calibration(q, p, ref):
    # In a local independent triad, parallel vectors have proportional
    # coefficients. Their unknown common scale cancels.
    if min(z.lo for z in p.values()) <= 0:
        raise ValueError("An unpopulated arm has no measured length ratio")
    return {j: ONE if j == ref else (q[j] * p[ref]) / (q[ref] * p[j]) for j in q}


def normalize(values):
    total = sum(values.values(), ZERO)
    return {i: x / total for i, x in values.items()}


def predict(q, lengths):
    return normalize({i: x / lengths[i] for i, x in q.items()})


def profile(x):
    return {i: y.report() for i, y in x.items()}


def check(q, lengths, p):
    predicted = predict(q, lengths)
    actual = normalize(p)
    errors = {i: absmax(predicted[i] - actual[i]) for i in q}
    return {
        "predicted": profile(predicted),
        "observed": profile(actual),
        "worst_including_errors": max(errors.values()),
        "max_point_error": max(
            abs(centre(predicted[i]) - centre(actual[i])) for i in q
        ),
        "separation": max(gap(predicted[i], actual[i]) for i in q),
    }


def experiment(a, rows):
    ref = {"P": "V", "V": "P", "W": "P", "X": "V", "Y": "W"}[a]
    (q, e), (r, f) = map(readings, rows)
    p, t = [terminals(a, row) for row in rows]
    ratios = calibration(q, p, ref)
    held = check(r, ratios, t)
    biased = []
    for i in q:
        alt = ratios.copy()
        alt[i] = alt[i] * point(F(21, 20))
        biased.append(check(r, alt, t)["separation"])
    rms = max(absmax(x[i] - y[i]) for x, y in [(q, p), (r, t)] for i in q)
    return ratios, {
        "local_reference": a + ref,
        "fit_current": profile(q),
        "fit_destinations": profile(p),
        "ratios": profile(ratios),
        "held_current": profile(r),
        "held": held,
        "least_gap_one_arm_five_percent_longer": min(biased),
        "wrong_pool_gap": check(r, ratios, p)["separation"],
        "max_first_moment_difference": rms,
        "max_quiet_tail": max(e, f),
    }


def direction_check():
    # Use only the independent signed response and transfer comparisons.
    # Include the alternate opening. No unit words or ranges are loaded.
    raw = read(COMPASS)
    rows = {}
    for label, team in raw["teams"].items():
        links, _ = compass_map.correspond(team)
        slots = {i: links["P" + i][0] for i in "KVW"}
        basis = {x: np.eye(3, dtype=int)[i] for i, x in enumerate("KVW")}
        frame = {
            "P": np.array(
                [basis[next(k for k in slots if slots[k] == i)] for i in range(3)]
            )
        }
        # Grow the frames on the X tree. The withheld YT pairing is
        # checked before forming displacements or choosing any lengths.
        root = nx.Graph([tuple(u) for u in links if set(u) != {"Y", "T"}])
        assert nx.is_tree(root)
        for i, j in nx.bfs_edges(root, "P"):
            _, perm = links[i + j]
            frame[j] = -frame[i][np.argsort(perm)]
        for edge, (slot, perm) in links.items():
            i, j = edge
            assert np.array_equal(frame[j][perm], -frame[i])
            assert links[j + i][0] == perm[slot]
        rows[label] = {
            i + j: frame[i][links[i + j][0]].tolist()
            for i, j in ("PK", "PV", "PW", "VX", "VH", "WZ", "WY", "XT", "YT")
        }
    first, second = rows.values()
    assert first == second
    return first


def infer(stars):
    # Calibrate seven edges with three local bearings only.
    L = {
        "PV": ONE,
        "PK": stars["P"]["K"],
        "PW": stars["P"]["W"],
        "VX": stars["V"]["X"],
        "VH": stars["V"]["H"],
    }
    for x in "ZY":
        L["W" + x] = L["PW"] * stars["W"][x]
    # The three independent coefficients of the comparison of paths to T.
    forecast = {**L, "XT": L["PW"], "YT": L["PV"]}
    observed = {**L, "XT": L["VX"] * stars["X"]["T"], "YT": L["WY"] * stars["Y"]["T"]}
    residuals = {
        "a": L["WY"] - L["VX"],
        "b": L["PV"] - observed["YT"],
        "c": observed["XT"] - L["PW"],
    }
    verification = {}
    for edge in ("XT", "YT"):
        verification[edge] = {
            "closure_prediction": forecast[edge].report(),
            "measured": observed[edge].report(),
            "separation": gap(forecast[edge], observed[edge]),
        }
    return {
        "lengths_from_three_stars_and_closure": profile(forecast),
        "lengths_from_five_stars_no_closure": profile(observed),
        "max_calibration_error": max(absmax(x - ONE) for x in observed.values()),
        "held_links": verification,
        "loop_residual": profile(residuals),
        "max_loop_norm": sum(absmax(x) for x in residuals.values()),
    }


def obstruction():
    # Auxiliary archive check, deliberately isolated from the meter.
    # Match each arm family to its two registered ports via the root.
    chart = read(CHART)["ports"]
    lookup = wave_source.fork.cached(chart)
    names = read(RAW)["names"]
    deltas = {}
    for j, site in enumerate("KVW"):
        (p,) = [p for p, r in lookup(names["P"]).items() if r == (names[site], True)]
        deltas[p] = np.eye(3, dtype=int)[j]
        deltas[wave_source.fork.OTHER[p]] = -deltas[p]
    graph = nx.Graph()
    directed = {}
    for s in chart:
        i = int(s)
        for p, (j, on) in lookup(i).items():
            if on and str(j) in chart:
                assert lookup(j)[wave_source.fork.OTHER[p]] == (i, True)
                graph.add_edge(i, j)
                directed[i, j] = deltas[p]
    assert nx.is_connected(graph)
    root = names["P"]
    words = {root: np.zeros(3, dtype=int)}
    for i, j in nx.bfs_edges(graph, root):
        words[j] = words[i] + directed[i, j]
    for (i, j), v in directed.items():
        assert np.array_equal(words[j] - words[i], v)
    points = np.array(list(words.values()))
    assert len(np.unique(points, axis=0)) == len(points)
    return {
        "stations": len(graph),
        "links": graph.size(),
        "independent_cycles": graph.size() - len(graph) + 1,
        "level_counts": {
            str(k): v for k, v in sorted(Counter(map(int, points.sum(axis=1))).items())
        },
        "distinct": len(np.unique(points, axis=0)),
        "word_rank": int(np.linalg.matrix_rank(points)),
    }


def passage(raw):
    # Neither the private pools nor destination counts enter the forecast.
    series = raw["interrupted_copies"]
    assert set(series) == {"PK", "PV", "PW", "VX"}
    measured = {}
    naive = {}
    for edge, rows in series.items():
        measured[edge] = flux([x[:3] for x in rows])[0]
        naive[edge] = flux([[p, z, c] for p, q, c, z in rows], positive=False)[0]

    def population(x):
        result = {s: ZERO for s in "PKVWX"}
        result["P"] = ONE
        for (a, b), z in x.items():
            result[a] = result[a] - z
            result[b] = result[b] + z
        return result

    predicted = population(measured)
    ctrl = population(naive)
    current = {
        "a": measured["PK"] - measured["VX"],
        "b": measured["PV"],
        "c": measured["PW"],
    }
    assert sum(raw["final_counts"].values()) == N
    obs = {i: freq(q) for i, q in raw["final_counts"].items()}
    centre = {"a": obs["K"] - obs["X"], "b": obs["V"] + obs["X"], "c": obs["W"]}
    wrong = current["a"] - measured["VX"] * point(F(1, 20))
    return {
        "net": profile(measured),
        "predicted": profile(predicted),
        "observed": profile(obs),
        "max_population_error": max(absmax(x - obs[i]) for i, x in predicted.items()),
        "current_sum": profile(current),
        "centroid": profile(centre),
        "max_centroid_error": max(absmax(x - centre[i]) for i, x in current.items()),
        "uncorrected_electric_change": profile(ctrl),
        "uncorrected_population_gap": max(gap(x, obs[i]) for i, x in ctrl.items()),
        "five_percent_extra_second_leg_gap": gap(wrong, centre["a"]),
    }


def make():
    raw = read(RAW)
    assert (
        raw["trials"] == N and raw["theta"] == THETA and raw["support"] == digest(CHART)
    )
    assert all(read(k)["manifest_sha256"] == PIN for k in [RAW, CHART, AXES, COMPASS])
    least = min(h["least"] - 3 * h["gram_error"] for h in read(AXES)["homes"].values())
    assert least > 0.105
    data = {a: experiment(a, v) for a, v in raw["rows"].items()}
    m = infer({a: x for a, (x, _) in data.items()})
    directions = direction_check()
    assert [directions[e] for e in ("PV", "VX", "XT", "PW", "WY", "YT")] == [
        [0, 1, 0],
        [-1, 0, 0],
        [0, 0, 1],
        [0, 0, 1],
        [-1, 0, 0],
        [0, 1, 0],
    ]
    count = sum(
        len(t["arrivals"]) + 9 * len(t["spectra"])
        for records in raw["rows"].values()
        for t in records
    )
    count += len(raw["passage"]["final_counts"]) + 12 * len(
        raw["passage"]["interrupted_copies"]
    )
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "run",
                "release",
                "seed",
                "sampling_seed",
                "trials",
                "theta",
            )
        },
        "inputs": {f.name: digest(f) for f in (RAW, AXES, CHART, COMPASS)},
        "entry_tolerance": float(EPS),
        "entries": count,
        "integration_per_bin": float(QUADRATURE),
        "sampling_bound": 2
        * count
        * exp(-2 * N * (float(EPS - QUADRATURE) - 1e-12) ** 2),
        "least_arm_eigenvalue_lower": least,
        "directions": directions,
        "stars": {k: r for k, (_, r) in data.items()},
        "global": m,
        "native": passage(raw["passage"]),
        "scale_freedom": obstruction(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
