"""Time both components of the two-guide scalar and test the smooth current limit."""

import json
from math import erfc, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import ai_zeros, airy, erf, j0

from . import cut_clock as clock
from .registration import HERE, digest

SIGNS = HERE / "cut_speed_signs.json"
ECHO = HERE / "cut_flight.json"
BASE = HERE / "cut_clock.json"
N = np.arange(771)
ROTATE = np.array([1, 1j, -1, -1j])[N % 4]
ALT = (-1) ** N
G = (sqrt(2) / 8) ** (1 / 3)
FIRST = -ai_zeros(1)[1][0] * G
EPS = 1e-12
U, V = 4 * EPS, 4 * sqrt(2) * EPS
ERR = U + V + U * V


def read(panel, d):
    x, y, u, v = 2 * np.array(panel[str(d)]).T - 1
    a, b = sqrt(2) * (x + 1j * y), 2 * (u + 1j * v)
    return a, b, a * b


def front(signs):
    a, b, w = signs
    v = w * ALT
    # No knowledge of the arm length or launch address in these two markers.
    j = int(np.argmax(v.real))
    rising = np.flatnonzero((v.imag[:-1] < 0) & (v.imag[1:] > 0))
    m = int(rising[np.argmin(abs(rising + 0.5 - j))])
    assert m in (j - 1, j) and min(abs(v.imag[j - 1 : j + 2])) > ERR
    slope = v.imag[m + 1] - v.imag[m]
    t = m - v.imag[m] / slope
    peak_gap = v[j].real - np.max(np.delete(v.real, j))
    assert peak_gap > 2 * ERR
    return {
        "peak": j,
        "peak_gap": peak_gap,
        "crossing": t,
        "crossing_error": ERR / (slope - 2 * ERR),
        "smoothed_share": abs(w[j - 1] + 2 * w[j] + w[j + 1]) / (4 * abs(w[j])),
        "peak_height": v[j].real,
        "pilots": [int(np.argmax(abs((ROTATE * f).real))) for f in (a, b)],
        "bracket": [m, *v.imag[m : m + 2]],
    }


def lobe(d):
    return sqrt(2) * d + FIRST * d ** (1 / 3)


def profile(signs, d):
    a, b, w = signs
    f = front(signs)
    j = f["peak"]
    z = d ** (1 / 3)
    s = (j - sqrt(2) * d) / z
    ai, ap = airy(-s / G)[:2]
    return {
        **f,
        "predicted": lobe(d),
        "scaled_real": [z * z * ALT[j] * w[j].real, (ai / G) ** 2],
        "scaled_imag": [d * ALT[j] * w[j].imag, ai * ap / G**3],
        "scaled_pilots": [
            *((z * (-1) ** d * ROTATE[j] * v[j]).real for v in (a, b)),
            ai / (sqrt(2) * G),
            sqrt(2) * ai / G,
        ],
    }


def smooth(w, n, c):
    # Mirror by the reciprocal transition. The reverse arm on a
    # translated launch has the same response as that arm here.
    t = N / n
    f = np.exp(1j * c * t - t * t / 2)
    return pi * n * (2 * (w @ f).real - w[0].real)


def predicted(rho, c):
    def h(p):
        return (
            sqrt(2 * pi) * p * np.exp(-0.5 * (p - c) ** 2) * j0(2 * sqrt(2 * p) * rho)
        )

    return quad(h, 0, 16, epsabs=1e-12, epsrel=1e-12)[0]


def same_distance(home, remote, echo):
    """Two calibrations using only a local lag and the measured half echo."""
    n = 64
    t = N / n
    h = echo["sweeps"] / (2 * n)
    shift = np.stack([t - h, t + h])
    line = np.exp(-0.5 * shift**2).mean(0)
    sky = sqrt(pi / 2) * (erf(shift[1] / sqrt(2)) - erf(shift[0] / sqrt(2))) / (2 * h)

    def local(f):
        return pi * n * (2 * (home @ f).real - (home[0] * f[0]).real)

    # Bound derivative of Gaussian by one. Every used weight is at most one.
    e = echo["response_error"] / 2
    tail = n * sqrt(pi / 2) * erfc((t[-1] - h - e / n) / sqrt(2))
    error = 2 * pi * n * (ERR * len(t) + tail) + 2 * pi * e * abs(home).sum()
    return {
        "observed": smooth(remote, n, 0),
        "symmetric_delay": local(line),
        "angular_delay": local(sky),
        "prediction_error": error,
    }


def clock_tail(w, old, echoes):
    prior = json.loads(BASE.read_bytes())
    assert digest(BASE) == echoes["source_sha256"][BASE.name]
    ratios = np.array([q["expected"] for q in prior["rows"][:10]])
    y, _ = clock.windows(clock.read(old["probabilities"], "AA")[0], ratios)
    tests = np.column_stack([y["start"], y["both"]])
    # Supply all ±770 measured lags to each launch coefficient. A
    # negative lag takes the reverse order, with equal positive wait.
    n = np.arange(-770, 771)[:, None]
    t = n + np.arange(clock.END) + 0.5
    inside = (t >= -clock.PAD) & (t < clock.END + clock.PAD)
    exact = np.sign(n) * w[abs(n)].imag
    leading = -16 / (pi * (n + (n == 0)) ** 3)

    def compare(raw, mask):
        m = np.array([np.sum(t * raw, axis=0), np.sum(0.5 * t * t * raw, axis=0)])
        dm = ERR * np.array(
            [np.sum(abs(t) * mask, axis=0), np.sum(0.5 * t * t * mask, axis=0)]
        )
        a, b = m @ tests
        da, db = dm @ abs(tests)
        assert np.all(abs(a) > da)
        age = b / a
        delta = (db + abs(age) * da) / (abs(a) - da)
        r = age[1:] / age[0]
        dr = (delta[1:] + abs(r) * delta[0]) / (abs(age[0]) - delta[0])
        return {
            "idle": round(float(age[0]), 7),
            "age_ratios": r.round(8).tolist(),
            "ratio_error": float(f"{max(dr):.4g}"),
        }

    row = echoes["timing"]["rows"]
    return {
        "cuts": [q["cuts"] for q in row],
        "target": ratios.tolist(),
        "echo": [q["echo_ratio"] for q in row],
        "fixed_stops": compare(inside * exact, inside),
        "tails_predicted": compare(np.where(inside, exact, leading), inside),
        "tails_read": compare(exact, 1),
        "last_lag": [w[-1].imag, leading[-1, 0]],
        "paired_first_moment": 2 * N @ w.imag,
    }


def make():
    raw = json.loads(SIGNS.read_bytes())
    echoes = json.loads(ECHO.read_bytes())
    old = json.loads(clock.INPUT.read_bytes())
    assert (
        digest(clock.MANIFEST)
        == raw["manifest_sha256"]
        == echoes["manifest_sha256"]
        == old["manifest_sha256"]
    )
    assert echoes["source_sha256"][clock.INPUT.name] == digest(clock.INPUT)
    data = {
        (home, int(d)): read(tape, d)
        for home, tape in raw["panels"].items()
        for d in tape
    }
    common = max(
        abs(data["A", d][2] - clock.read(old["probabilities"], p)[0]).max()
        for p, d in [("AA", 0), ("AB", 2), ("BA", -2)]
    )
    refs = {d: s for (home, d), s in data.items() if home == "A" and d > 0}
    marks = {d: profile(s, d) for d, s in refs.items()}
    mirror = max(
        np.max(np.abs(np.array(s) - data["A", abs(d)])) for (_, d), s in data.items()
    )
    fronts = {(h, d): front(s) for (h, d), s in data.items() if d}
    assert all(
        f["peak"] == marks[abs(d)]["peak"] and f["pilots"] == marks[abs(d)]["pilots"]
        for (h, d), f in fronts.items()
    )
    diffs = [
        abs(f["crossing"] - marks[abs(d)]["crossing"]) for (h, d), f in fronts.items()
    ]
    # Independent active return measured by each home.
    checks = {}
    ids = echoes["first_taps"]
    for (a, b), row in echoes["echoes"].items():
        d = (ids[b] - ids[a]) // 2
        flight = row["sweeps"] / 2
        t = fronts[a, d]["crossing"]
        checks[a + b] = {
            "half_echo": flight,
            "raw_difference": t - flight,
            "corrected_difference": t - lobe(flight / sqrt(2)),
        }
    comparison = []
    for r in (3, 4, 6, 8, 10):
        n = r * r
        bound = (
            2
            * pi
            * n
            * (
                ERR * np.exp(-0.5 * (N / n) ** 2).sum()
                + n * sqrt(pi / 2) * erfc(N[-1] / (sqrt(2) * n))
            )
        )
        for c in (0, 1, -1):

            def value(d, n=n, c=c):
                x = [smooth(s[2], n, c) for (h, a), s in data.items() if abs(a) == d]
                return [min(x), max(x)]

            comparison.append(
                {
                    "N": n,
                    "phase": c,
                    "absolute_error": bound,
                    "local": value(0),
                    "root": value(r),
                    "linear": value(n),
                }
            )
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "release",
                "run",
                "seed",
                "first_taps",
                "writes_per_sweep",
            )
        },
        "source_sha256": {p.name: digest(p) for p in [SIGNS, ECHO, clock.INPUT, BASE]},
        "max_previous_lag_error": common,
        "max_reciprocity_error": mirror,
        "max_crossing_difference": max(diffs),
        "trial_count": len(fronts),
        "sign_tolerance": EPS,
        "max_timing_error": max(f["crossing_error"] for f in fronts.values()),
        "minimum_peak_gap": min(f["peak_gap"] for f in fronts.values()),
        "fast": marks,
        "active_returns": checks,
        "modular_timing": clock_tail(data["A", 2][2], old, echoes),
        "same_distance": {
            "D" + b: same_distance(
                data["D", 0][2],
                data["D", (ids[b] - ids["D"]) // 2][2],
                echoes["echoes"]["D" + b],
            )
            for b in "BG"
        },
        "smooth": comparison,
        "limits_local_root_linear": {
            str(c): [predicted(0, c), predicted(1, c), 0] for c in (0, 1, -1)
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
