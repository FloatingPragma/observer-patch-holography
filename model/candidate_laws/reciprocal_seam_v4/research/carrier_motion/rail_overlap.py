"""Reference test of two optical charts on registered marked histories."""

import json
from itertools import combinations
from math import pi

import numpy as np

from .flight import spectrum
from .rail_motion import LABELS, lookup, prefix, read
from .registration import HERE, digest

REF = ["G0", "G1", "A1", "B1", "J2", "K3"]
ETA = np.diag([-1.0, 1, 1, 1])
J = np.zeros((6, 6))
J[1:5, 1:5] = ETA
J[0, 5] = J[5, 0] = -0.5


def history(a):
    tags = read("rail_tags")
    assert a["inputs"]["rail_tags.json"] == digest(HERE / "rail_tags.json")
    assert a["inputs"]["rail_signals.json"] == digest(HERE / "rail_signals.json")
    paths = prefix(read("rail_signals")["edges"]).tolist()
    (t,) = [
        t
        for t in tags["trials"]
        if t["marked"]
        and t["launch"] == tags["guide"][0]
        and t["tag"] == "1"
        and not t["flip"]
    ]
    records = {}
    for flux, seen, p, q, good, bad in t["rows"]:
        left = [0, *[paths.index(v) for v in flux], lookup(a["panels"]["P"], p)]
        right = [
            0,
            *[tags["guide"].index(v) for v in seen],
            lookup(a["panels"]["Q"], q),
        ]
        assert left == right and good > 0 and bad == 0
        word = "".join(LABELS[v] for v in left)
        records[word] = records.get(word, 0) + good
    assert sum(records.values()) == tags["shots"]
    return records


def timing(a):
    # Conditional transfer from equally spaced unmonitored clock calibrations.
    windows = np.asarray(a["clock"][1:]) / np.arange(1, len(a["clock"]))[:, None]
    lo, hi = windows[:, 0].max(), windows[:, 1].min()
    assert 0 < lo <= hi
    return {"common_modular_increment": [lo, hi]}


def bank(order):
    P = spectrum()
    G = np.einsum("aij,bji->ab", P, P - P.conj()).real
    piv = [0, 1, 4]
    n = np.linalg.solve(np.linalg.cholesky(G[np.ix_(piv, piv)]), G[piv]).T
    np.testing.assert_allclose(n @ n.T, G, atol=1e-12)
    return np.column_stack([np.ones(12), -n[order]])


def lift(x):
    return np.column_stack([np.ones(len(x)), x, ((x @ ETA) * x).sum(axis=1)])


def sq(x):
    d = x[:, None] - x[None, :]
    return ((d @ ETA) * d).sum(axis=2)


def fit(x, y, tol=1e-8):
    """Six matched events, complete non-null graph. The theorem also allows missing ratios."""
    U, V = lift(x), lift(y)
    if (
        U.shape != (6, 6)
        or np.linalg.matrix_rank(U) < 6
        or np.linalg.matrix_rank(V) < 6
    ):
        raise ValueError("independent references required")
    a, b = sq(x), sq(y)
    pairs = list(combinations(range(6), 2))
    if any(a[i, j] * b[i, j] <= 0 for i, j in pairs):
        raise ValueError("interval signs disagree or vanishing interval")
    d = b / (a + np.eye(6))
    w = d[0] / np.sqrt(d[0, 1] * d[0, 2] / d[1, 2])
    w[0] = np.sqrt(d[0, 1] * d[0, 2] / d[1, 2])
    residual = max(abs(d[i, j] / (w[i] * w[j]) - 1) for i, j in pairs)
    if residual > tol:
        raise ValueError("inconsistent interval ratios")
    T = np.linalg.solve(U, V / w[:, None]).T
    if np.max(abs(T.T @ J @ T - J)) > tol:
        raise ValueError("inconsistent lift")
    # Future tangent at the first event, with positive denominator.
    line = T @ np.r_[0.0, 1.0, 0.0, 0.0, 0.0, -2 * x[0, 0]]
    if line[1] - y[0, 0] * line[0] <= 0:
        raise ValueError("time reversal")
    return T, float(residual)


def cast(x, T):
    r = lift(x) @ T.T
    alpha = r[:, 0]
    if alpha.min() <= 0:
        raise ValueError("leaves positive chart")
    return r[:, 1:5] / alpha[:, None], alpha


def stationary(times, endpoint, slope):
    # Supplied proper intervals on a separate clock at rest in its own chart.
    writes = np.linspace(times.min(), times.max(), 4)
    durations = -np.diff(np.log(endpoint - writes)) / slope
    return writes, durations


def calibrate(raw, endpoint):
    writes, durations = raw
    if (
        np.min(np.diff(writes)) <= 0
        or np.min(durations) <= 0
        or writes.max() >= endpoint
    ):
        raise ValueError("invalid clock data")
    slopes = -np.diff(np.log(endpoint - writes)) / durations
    if np.ptp(slopes) > 1e-8:
        raise ValueError("future rate inconsistent with proper intervals")
    return slopes[0], {
        "optical_marks": writes.tolist(),
        "proper_durations": durations.tolist(),
        "first_slope_magnitude": float(slopes[0]),
        "held_slope_spread": float(np.ptp(slopes)),
    }


def rates(T, x, y, alpha, names, clocks):
    # Read the two optical endpoints from the time row, without clock matches.
    j = 2 + np.abs(T[0, 2:]).argmax()
    if abs(T[0, j]) < 1e-9:
        raise ValueError("no denominator variation")
    bq = T[1, j] / T[0, j]
    bp = bq * T[0, 0] - T[1, 0]
    if np.max(abs(T[1] - bq * T[0] - np.r_[-bp, 1.0, 0.0, 0.0, 0.0, 0.0])) > 1e-8:
        raise ValueError("no common future boundary in these time axes")
    t = x[:, 0] - bp
    u = y[:, 0] - bq
    # Five comparisons constrain the six coefficients of converted W_P and W_Q.
    M = np.column_stack([np.ones(len(x)), t, t * t, -alpha, -alpha * u, -alpha * u * u])
    sel = [names.index(e) for e in ("G2", "B2", "H2", "G0", "K3")]
    D = M[sel]
    # Pin the remote linear coefficient to remove one common choice of proper unit.
    F = np.delete(D, 4, axis=1)
    # Synthetic rates in different proper units. Identify the conversion from G2 only.
    p, pc = calibrate(clocks[0], bp)
    q, qc = calibrate(clocks[1], bq)
    P = -p * t
    Q = -q * u
    ratio = alpha * Q / P
    # Bounded quadratic, positive on the observed interval, agrees at the first four sites.
    offset = -0.1 * (t - t[sel[0]]) * (t - t[sel[3]])
    bent = P + p * offset
    assert min(bent) > 0
    alt = alpha * Q / bent

    return {
        "rest_references": {"P": pc, "Q": qc},
        "four_rate_control": {
            "retained_ratio_error": float(np.max(abs(alt[sel[:4]] - ratio[sel[0]]))),
            "fifth_ratio_change": float(abs(alt[sel[4]] - ratio[sel[0]])),
        },
        "inferred_time_endpoints": [float(bp), float(bq)],
        "three_denominators": alpha[sel[:3]].tolist(),
        "rate_events": [names[i] for i in sel],
        "fixed_scale_inverse_infinity_norm": float(
            np.linalg.norm(np.linalg.inv(F), ord=np.inf)
        ),
        "fit_parameters": np.linalg.solve(F, D[:, 4]).tolist(),
        "proper_unit_ratio": float(ratio[sel[0]]),
        "all_rate_ratio_error": float(np.max(abs(ratio - ratio[sel[0]]))),
        "constant_rate_three_site_spread": float(np.ptp(alpha[sel[:3]])),
    }


def reference(a, words, delta):
    # Separate supplied optical layer. No additional field or clock measurements.
    names = REF + sorted(
        {v + str(k) for w in words for k, v in enumerate(w)} - set(REF)
    )
    rows = [LABELS.index(n[0]) for n in names]
    t = -28 * np.exp(-2 * pi * delta * np.array([int(n[1]) for n in names]))

    def local(h, unit):
        return np.column_stack([t, np.array(a["panels"][h]["positions"])[rows]]) / unit

    x = local("P", 8)
    x[:, 0] += 1
    z = local("Q", 5)
    B = np.array([0, 0.115, 0.08, 0.03])
    q = ((z @ ETA) * z).sum(axis=1)
    den = 1 + 2 * z @ B + (B @ B) * q
    assert den.min() > 0
    y = (z + q[:, None] * B) / den[:, None]
    y[:, 0] -= 0.5
    clocks = (stationary(x[:, 0], 1.0, 1.6), stationary(y[:, 0], -0.5, 1.0))
    H = bank(np.arange(12))
    K = bank(np.array([9, 4, 3, 11, 1, 6, 2, 10, 5, 8, 0, 7]))
    P = x @ H.T
    Q = y @ K.T

    def decode(p, h):
        return np.linalg.lstsq(h[:8], p[:, :8].T, rcond=None)[0].T

    X = decode(P, H)
    Y = decode(Q[:6], K)
    T, resid = fit(X[:6], Y)
    predicted, alpha = cast(X, T)
    gap = abs(predicted @ K.T - Q)
    mp = {s: i for i, s in enumerate(names)}
    ids = np.array([[mp[v + str(k)] for k, v in enumerate(w)] for w in words])

    def slack(c):
        d = np.diff(c[ids], axis=1)
        return float(np.min(d[:, :, 0] - np.linalg.norm(d[:, :, 1:], axis=-1)))

    # A reflection in the lift-normal to five anchors fixes their entire records.
    _, _, vh = np.linalg.svd(lift(X[:5]) @ J)
    n = vh[-1]
    sign = n @ J @ n
    R = np.eye(6) - 2 * np.outer(n, n @ J) / sign
    alt, other = cast(X, T @ R)
    return {
        "reference_events": REF,
        "withheld_events": names[6:],
        "pair_ratio_residual": resid,
        "lift_form_error": float(np.max(abs(T.T @ J @ T - J))),
        "denominator_min": float(alpha.min()),
        "held_Q_cut_count": int(12 * len(names) - 6 * 8),
        "max_held_Q_error": float(max(gap[6:].max(), gap[:6, 8:].max())),
        "min_future_slack": [slack(X), slack(predicted)],
        "rate_test": rates(T, X, y, alpha, names, clocks),
        "five_anchor_control": {
            "normal_square": float(sign),
            "first_five_error": float(np.max(abs(alt[:5] - Y[:5]))),
            "sixth_cut_change": float(np.max(abs((alt[5] - Y[5]) @ K.T))),
            "min_denominator": float(other.min()),
            "min_future_slack": slack(alt),
        },
    }


def make():
    a = read("rail_motion")
    words = history(a)
    bound = timing(a)
    return {
        "source": a["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in [
                "rail_motion.json",
                "rail_tags.json",
                "rail_signals.json",
                "rail_clock.json",
            ]
        },
        "scope": "2a to 2b. Marked histories on P and Q material charts. Non-affine optical cuts and proper rates are separate reference data.",
        "registered": {"words": len(words), "shots": sum(words.values()), **bound},
        "supplied_reference": reference(
            a, words, np.mean(bound["common_modular_increment"])
        ),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
