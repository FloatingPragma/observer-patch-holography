"""Optical predictions for four timed ends, conditional on identifying the angular instrument.

Only the symmetric ranges enter the hyperboloid construction. The
triangle times set the changes of clock convention for velocities.
The polarization control is a different measurement on these ends.
"""

import json
from fractions import Fraction as F
from itertools import permutations
from math import exp, pi, sinh

import numpy as np

from . import return_frames as frames
from . import signal_reader as signal
from . import surface_kernel
from .registration import HERE, digest

END = frames.END
ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def chart(raw, scale):
    """Place the observer at rest. Form the angle at its own origin."""
    points = {}
    vectors = {}
    times = {}
    angles = {}
    for o in END:
        i = END.index(o)
        t = frames.timing(raw[o]["counts"], o)
        c = np.cosh(scale * (t + t.T) / 2)
        x = signal.sight(c, END, END[i:] + END[:i])
        rank = np.linalg.det(x)
        assert abs(rank) > 1e-6 and np.max(abs(x @ ETA @ x.T - c)) < 1e-10
        far = np.argsort(c[i])[-2:]
        a, b = x[far, 1:]
        angles[o] = float((a @ b) / np.linalg.norm(a) / np.linalg.norm(b))
        links = list(permutations(range(4), 2))
        dt = np.array([t[j, k] for j, k in links])
        legs = signal.logarithm(
            np.array([x[j] for j, _ in links]), np.array([x[k] for _, k in links])
        )
        vectors[o] = legs / dt[:, None]
        points[o] = x
        times[o] = dt
    errors = []
    for p, q in permutations(END, 2):
        m = np.linalg.solve(points[p], points[q])
        errors.append(np.max(abs(m @ ETA @ m.T - ETA)))
        pred = (vectors[p] @ m) * (times[p] / times[q])[:, None]
        errors.append(np.max(abs(pred - vectors[q])))
    return angles, float(max(errors))


def spectrum(short, long):
    length = np.array([short, long])
    zeros = pi / length
    for i, k in enumerate(zeros):
        assert abs(surface_kernel.factor(length, k)[i]) < 1e-13
    return {
        "d_over_sinh_d": surface_kernel.factor(length, 0).tolist(),
        "first_zero": zeros.tolist(),
        "long_over_short": float(zeros[1] / zeros[0]),
    }


def return_bound(raw):
    """A positive lower bound at every frequency, including all late returns.

    The histogram for iji contains no other positives, so its total
    mass is at most the product of the two next-name upper bounds.
    Separate the visit-three coefficient before taking absolute values.
    """
    eps = frames.reader.blind.EPS
    n = raw["repeats_per_source"]
    rows = {}
    for i, j in ("AF", "FA", "EG", "GE"):
        maximum = F(1)
        observed = F(1)
        for a, b in [(i, j), (j, i)]:
            col = raw["untimed"][a]
            maximum *= sum(map(F, raw["first"][a][b])) + F(raw["silent"][a])
            observed *= F(col[b] + col["?"], n) + eps
        name = i + j + i
        first = F(raw["by_clock"][i]["probability"][name][3])
        count = F(raw["by_clock"][i]["counts"][name][3], n) - eps
        exact = 2 * first - maximum
        lower = 2 * count - observed
        assert exact > lower > 0
        rows[name] = {
            "ideal_lower": float(exact),
            "count_lower": float(lower),
            "visit_three_lower": float(count),
            "total_upper": float(observed),
        }
    return {
        "short_returns": rows,
        "union_risk_including_name_test": 72 * exp(-2 * n * float(eps) ** 2),
    }


def run():
    raw = frames.reader.read()
    table = raw["by_clock"]
    t = frames.timing(table["A"]["counts"], "A")
    short, long = np.unique((t + t.T) / 2)[1:]
    control = HERE / "walk_polarization.json"
    terminals = json.loads(control.read_bytes())["terminal"]
    rates = np.stack(
        [
            np.array(terminals[i]["joint"]) / np.array(terminals[i]["arrival"])[:, None]
            for i in END
        ]
    )
    cases = []
    for scale in (0.25, 0.5, 1.0):
        angles, error = chart(table, scale)
        s, L = scale * short, scale * long
        cosine = 1 - 2 * (sinh(s / 2) / sinh(L)) ** 2
        assert max(abs(x - cosine) for x in angles.values()) < 1e-12
        cases.append(
            {
                "inverse_radius_per_visit": scale,
                "angle_cosines": angles,
                "max_frame_error": error,
                "predicted_spectrum": spectrum(s, L),
            }
        )
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "word_sha256": digest(frames.reader.blind.SOURCE),
        "port_sha256": digest(control),
        "clock_order": END,
        "flat_cosine": float(1 - 0.5 * (short / long) ** 2),
        "hypotheses": cases,
        "zero_ratio_from_clocks": float(short / long),
        "direct_transfer_test": return_bound(raw),
        "polarization": {
            "max_spread_per_conditional_probability": float(
                np.ptp(rates, axis=0).max()
            ),
            "number_of_pass_settings_per_end": int(rates[0].size),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
