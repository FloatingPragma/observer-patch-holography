"""The same three time comparisons give curvature and elapsed intervals.

Use the central placements only. The guide reading, local odd gates and
remote modular comparison are kept separate all the way to the test.
"""

import json
from math import asinh, log, pi, sqrt

import numpy as np

from ...openwave.row_28.refined_lags import stencil
from . import cut_clock as cc
from . import guide_marks as gm
from .registration import digest

MARKS = [7, 4, 0]
PAIRS = ([0, 1, 0], [1, 2, 2])
GAIN_ERR = 1e-9
SIGN_ERR = 1e-15
GROUP = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"


def chord(lengths):
    a, b, c = lengths
    if min(a, b, c) <= 0:
        raise ValueError("Need timelike chords")
    return ((c - a - b) * (c + a + b) * (c - a + b) * (c + a - b)) / (a * b * c) ** 2


def elapsed(x, k):
    if k < 0:
        raise ValueError("Positive curvature comparison")
    return x if k == 0 else 2 * asinh(sqrt(k) * x / 2) / sqrt(k)


def geodesic(d, err):
    a, b, c = d
    u, v, w = err
    if c - w <= a + u + b + v or min(d - err) <= 0:
        raise ValueError("Curvature sign unresolved")
    # All four factors are positive. Use interval products without
    # assuming independence of a repeated reading.
    terms = np.array([c - a - b, c + a + b, c - a + b, c + a - b])
    r = sum(err)
    k = chord(d)
    low = np.prod(terms - r) / np.prod(d + err) ** 2
    high = np.prod(terms + r) / np.prod(d - err) ** 2
    span = [
        [elapsed(x - e, high), elapsed(x + e, low)] for x, e in zip(d, err, strict=True)
    ]
    return {
        "curvature": k,
        "band": [low, high],
        "gap": c - a - b,
        "durations": [elapsed(x, k) for x in d],
        "duration_bounds": span,
        "modular_prediction": [asinh(sqrt(k) * x / 2) / pi for x in d],
    }


def measure(home, budget, N):
    # At the central settings all directions coincide. Every lag is
    # integral. No inferred proper duration enters these comparisons.
    if N % 10:
        raise ValueError("Require whole sweeps")
    delay = N // 10 * np.array([3, 4, 7])
    weights = np.correlate(stencil(), stencil(), mode="full")
    idx = delay[:, None] + np.arange(-8, 9)
    if idx.max() >= len(home) or idx.min() < 2:
        raise ValueError("Lag")
    q = -pi * N * N * (home[idx].real @ weights)
    dq = pi * N * N * (budget[idx] @ abs(weights)) + 1e-11
    if np.any(q <= dq):
        raise ValueError("Time response")
    d = 1 / np.sqrt(q)
    err = 1 / np.sqrt(q - dq) - d + 1e-13
    return d, err


def affine(g, d, err, eg=GAIN_ERR):
    if np.any(g <= eg) or np.any(d <= err):
        raise ValueError("No positive scale")
    rates = -np.diff(g) / d[:2]
    r = (2 * eg + abs(rates) * err[:2]) / (d[:2] - err[:2])
    defect = max(d[:2] + err[:2]) * (abs(rates[1] - rates[0]) + sum(r))
    if defect + eg >= min(g):
        raise ValueError("Unresolved lapse")
    l = log(g[0] / g[-1])
    h = (g[0] - g[-1]) / sum(d[:2])
    # Global affine chord, with the three-point deviation bound.
    first = np.r_[0, d[0], sum(d[:2])]
    gain = g[0] - h * first
    tau = np.diff(-np.log(gain)) / h if h != 0 else d[:2] / g[0]
    # For each step its secant differs from the actual curve by
    # at most twice the global tube radius. Include measured gains.
    bounds = []
    for j in range(2):

        def limit(z, j=j):
            a, b = g[j : j + 2] - z * (2 * defect + eg)
            x = d[j] + z * err[j]
            return x / (a if a == b else (a - b) / log(a / b))

        bounds.append([limit(-1), limit(1)])
    return {
        "slope": rates,
        "slope_error": r,
        "max_departure": defect,
        "global_h": h,
        "log_expansion": l,
        "duration_chord": tau,
        "duration_bounds": bounds,
    }


def panel(g, d, e):
    i, j = PAIRS
    factor = np.sqrt(g[i] * g[j])
    chord_size = d / factor
    de = (d + e) / np.sqrt((g[i] - GAIN_ERR) * (g[j] - GAIN_ERR)) - chord_size
    geom = geodesic(chord_size, de)
    cal = affine(g, d, e)
    return {"length": chord_size, "length_error": de, "geo": geom, "rate": cal}


LONG = cc.HERE / "joint_time_signs.json"


def long_data():
    raw = json.loads(LONG.read_bytes())
    assert raw["manifest_sha256"] == GROUP and raw["cut_clock_sha256"] == digest(
        cc.INPUT
    )
    assert raw["directions"] == ["AA", "AB", "BA"]
    a, b = np.moveaxis(2 * np.array(raw["yes"]) / raw["digits"] - 1, -1, 0)
    z = a + 1j * b
    data = {}
    for j, key in enumerate(raw["directions"]):
        u, v = z[:, j].T
        radius = 2 * sqrt(2) * cc.SIGN_ERROR
        data[key] = (u * v, (abs(u) + abs(v)) * radius + radius**2)
    return data


def grid(data, n):
    # One fixed window. A reconstructs the modular operator on real tests.
    # B reads two derivatives by integration against their primitives.
    (home, dh), (ab, ea), (ba, eb) = (data[k] for k in ("AA", "AB", "BA"))
    clk = cc.Clock(home, n)
    t = np.arange(305) / 1024
    k = np.arange(-n // 5, n + n // 5)
    z = k[:, None] - np.arange(n)
    lag = np.where(z >= 0, ab[abs(z)].imag, -ba[abs(z)].imag)
    er = np.where(z >= 0, ea[abs(z)], eb[abs(z)])
    x = (np.arange(n) + 0.5) / n
    y = (k + 0.5) / n
    v = np.clip(y, 0, 1)
    mask = np.stack([v - v * v / 2, v * v / 2]) * gm.smooth((1.2 - y) * 20)
    op = mask @ lag
    drift, info = gm.drift(clk, dh * (gm.HOME / cc.SIGN_ERROR), op, mask @ er, t)
    f = x * (1 - x)
    a, b = x * f, (1 - x) * f

    # The two signals are finite exponential sums. Keep a rigorous
    # interpolation allowance to bound crossings between grid points.
    def signal(row, probe):
        coeff = (row @ clk.u) * (clk.u.conj().T @ (clk.s @ probe))
        y = coeff @ np.exp(1j * np.outer(clk.log, t))
        assert max(abs(y.imag)) < 1e-9
        return y.real, (abs(coeff) @ clk.log**2) / (8 * 1024**2) + 1e-10

    u, cu = signal(op[0], a)
    w, cw = signal(op[1], b)
    if u[0] < 0:
        u, w = -u, -w
    du = drift[0] * sqrt(a @ clk.s @ a)
    dw = drift[1] * sqrt(b @ clk.s @ b)
    if min(u - du) <= cu:
        raise ValueError("No marker")
    q = w / u
    eq = (dw + abs(q) * du) / (abs(u) - du) + 1e-10
    if min(q - eq) <= 0:
        raise ValueError("No orientation")
    lo = (q - eq) / (q[0] + eq[0])
    hi = (q + eq) / (q[0] - eq[0])
    if min(lo[:-1] - hi[1:]) <= 0:
        raise ValueError("Indeterminate grid order")
    return (
        t,
        q / q[0],
        lo,
        hi,
        {
            **info,
            "largest_ratio_band": max(hi - lo),
            "zero_gain": q[0],
            "interpolation_allowances": [cu, cw],
        },
        (u, w, du, dw, q[0] - eq[0], q[0] + eq[0]),
    )


def crossings(t, signals, radii, lower, upper):
    u, w, du, dw, z0, z1 = signals
    a, b = radii
    # Over an entire cell the perturbation estimate is largest at
    # the right end. Bound the two linear interpolants there and
    # intersect the half-intervals on which a root remains possible.
    spans = []
    for k, x in enumerate(t[:-1]):
        y = t[k + 1]
        i = slice(k, k + 2)
        e = du[k + 1] + a
        f = dw[k + 1] + b
        low = w[i] - f - upper * z1 * (u[i] + e)
        high = lower * z0 * (u[i] - e) - w[i] - f
        left, right = 0.0, 1.0
        for v0, v1 in (low, high):
            if min(v0, v1) > 0:
                left = 2.0
                break
            if v0 > 0:
                left = max(left, v0 / (v0 - v1))
            if v1 > 0:
                right = min(right, v0 / (v0 - v1))
        if left <= right:
            spans.append([x + left * (y - x), x + right * (y - x)])
    if not spans:
        raise ValueError("No continuous crossing")
    return [spans[0][0], spans[-1][1]]


def compare(table, words, err, predicted):
    t, ratios, lo, hi, stats, signals = table
    readings = []
    for (i, j), s in zip(zip(*PAIRS, strict=True), predicted, strict=True):
        upper = (words[j] + err) / (words[i] - err)
        lower = (words[j] - err) / (words[i] + err)
        high = t[hi < lower]
        low = t[lo > upper]
        if not len(high) or not len(low):
            raise ValueError("Comparison outside scan")
        bracket = [low[-1], high[0]]
        readings.append(
            {
                "word_ratio": words[j] / words[i],
                "grid_bracket": bracket,
                "continuous": crossings(
                    t, signals, stats["interpolation_allowances"], lower, upper
                ),
                "estimate": np.interp(words[j] / words[i], ratios[::-1], t[::-1]),
                "predicted": s,
                "inside": bool(bracket[0] <= s <= bracket[1]),
            }
        )
    return {**stats, "readings": readings}


def calibrate(table, words, err, geo):
    out = compare(table, words, err, geo["modular_prediction"])

    def fit(key):
        times = np.array([r[key] for r in out["readings"]])
        allowed = np.array(geo["duration_bounds"]) / times[:, ::-1]
        low, high = max(allowed[:, 0]), min(allowed[:, 1])
        return {
            "per_interval": allowed,
            "maximum_lower": low,
            "minimum_upper": high,
            "compatible": bool(low <= high),
        }

    return {**out, "grid": fit("grid_bracket"), "continuous": fit("continuous")}


def make():
    raw = json.loads(cc.INPUT.read_bytes())
    prior = json.loads(cc.PRIOR.read_bytes())
    calibration = json.loads(cc.WORDS.read_bytes())
    assert (
        digest(cc.MANIFEST)
        == raw["manifest_sha256"]
        == prior["manifest_sha256"]
        == GROUP
    )
    assert prior["source_sha256"][cc.WORDS.name] == digest(cc.WORDS)
    home, budget = cc.read(raw["probabilities"], "AA")
    budget *= SIGN_ERR / cc.SIGN_ERROR
    long = long_data()
    assert max(abs(long["AA"][0][: len(home)] - home)) < 2e-14
    tables = {n: grid(long, n) for n in (320, 640, 1280, 2560)}
    panels = {}
    for key, p in prior["panels"].items():
        rec = np.array(p["input_words_and_calibration"])[MARKS]
        word_inverse = np.linalg.inv(calibration["fields"][key]["four_rows"])[0]
        words = rec[:, :4] @ word_inverse
        dw = abs(word_inverse).sum() * cc.WORD_ERROR
        g = 2 * rec[:, 8]
        scan = {}
        for N in (100, 200, 400, 1000):
            d, e = measure(home, budget, N)
            a = panel(g, d, e)
            scan[str(N)] = {
                "lag": d,
                "lag_error": e,
                "closure": d[2] - d[1] - d[0],
                "max_error_against_settings": max(abs(d - np.array([0.3, 0.4, 0.7]))),
                **a,
            }
        nominal = scan["1000"]
        nominal["ideal_conversion"] = 2 * pi / np.sqrt(nominal["geo"]["band"][::-1])
        original = np.zeros((8, 8))
        original[np.triu_indices(8, 1)] = p["real_upper_triangle"]
        original += original.T
        initial = 1 / np.sqrt(-original[MARKS, :][:, MARKS][PAIRS])
        panels[key] = {
            "original_curvature": chord(initial),
            "six_cut_curvature": p["readout"]["curvature"],
            "trigger": g,
            "words": words,
            "word_error": dw,
            "scan": scan,
            "static_control": affine(np.ones(3), d, e, 0),
            "immediate_control": panel(2 * rec[:, 9], d, e),
            "compared": {
                str(n): calibrate(table, words, dw, nominal["geo"])
                for n, table in tables.items()
            },
        }
    return {
        "scope": "Prepared settings. Consecutive proper intervals require the clock and gain identifications. The remote scan uses a single fixed modular algebra per window.",
        **{
            key: prior[key]
            for key in ("release", "run", "manifest_sha256", "homes", "group")
        },
        "input_sha256": {
            f.name: digest(f) for f in (cc.INPUT, cc.PRIOR, cc.WORDS, LONG)
        },
        "marks": MARKS,
        "gain_tolerance": GAIN_ERR,
        "home_sign_tolerance": SIGN_ERR,
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False, default=lambda v: v.tolist()))
