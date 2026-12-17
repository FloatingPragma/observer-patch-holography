"""Which measurements share the G modular flow? What changes on an isolated pair?"""

import json
from fractions import Fraction
from itertools import combinations
from math import asin, asinh, exp, log, pi, sqrt

import numpy as np

from .rail_transfer import read, unpack
from .registration import HERE, digest

SOURCE = HERE.parents[1] / "openwave/row_26/free_return.json"


def compatible(row):
    """Test every off-diagonal phase, allowing all phase wraps."""
    c = row["clock"]
    z, v = np.linalg.eig(unpack(row["operator"]))
    idx = np.argsort(-abs(v[0]))
    z = z[idx]
    w = np.asarray(c["weights"])
    np.testing.assert_allclose(abs(v[0, idx]) ** 2, w, atol=1e-10)
    e = c["weight_error"]
    a, b = c["step"]
    phi = 4 * asin(row["operator_error"] / 2) + 1e-10
    readings = []
    for i, j in combinations(range(len(z)), 2):
        lower = a * log((w[i] - e) / (w[j] + e))
        upper = b * log((w[i] + e) / (w[j] - e))
        t = float(np.angle(z[j] / z[i]))
        dist = abs(np.angle(np.exp(1j * (t - (lower + upper) / 2))))
        min_error = float(dist - (upper - lower) / 2 - phi)
        readings.append([i + 1, j + 1, t, lower, upper, min_error])
    survivors = [r[:2] for r in readings if r[-1] <= 0]
    assert survivors == [c["chosen"]]
    # For simple spectrum a reference implementing the complete step must
    # commute with the return. Its log range has to cover every phase.
    angles = np.sort(np.angle(z))
    gaps = np.diff(np.r_[angles, angles[0] + 2 * pi])
    arc = float(2 * pi - max(gaps))
    # Reorder just beyond the largest empty arc to exhibit equality on the
    # central estimates, irrespective of the common phase.
    start = angles[(int(np.argmax(gaps)) + 1) % len(z)]
    lifts = np.mod(np.angle(z) - start + 1e-10, 2 * pi) - 1e-10
    assert abs(lifts.max() - lifts.min() - arc) < 1e-9
    s = c["angular_step"]
    ref = (s[0] + s[1]) / (2 * log(w[0] / w[7]))
    hypothetical = np.exp(-lifts / ref)
    hypothetical /= sum(hypothetical)
    assert abs(hypothetical[0] / hypothetical[7] - w[0] / w[7]) < 1e-8
    phase = np.exp(-1j * ref * np.log(hypothetical))
    assert np.max(abs(phase / phase[0] - z / z[0])) < 1e-10
    return {
        "ordered_ranks": survivors,
        "closest_excluded": min(
            (r for r in readings if r[-1] > 0), key=lambda r: r[-1]
        ),
        "real_dimension": len(z) + 2 * len(survivors),
        "all_real_dimensions": len(z) ** 2,
        "required_arc_lower": arc - phi,
        "min_ratio_lower": exp((arc - phi) / b),
        "observed_ratio_upper": (w[0] + e) / (w[-1] - e),
        "alternative_weights": hypothetical.tolist(),
        "alternative_step": ref,
        "line_columns": [
            "i",
            "j",
            "angle",
            "predicted_low",
            "predicted_high",
            "gap_lower",
        ],
        "lines": readings,
    }


def infer(p, odd, err):
    """The ratio and modular gap need no frequency branch assumption."""
    if not (0 < p - err and p + err < 1 and 0 <= odd - err and odd + err <= 1):
        raise ValueError("Need resolved hop and exchange-odd probabilities")
    ratios = [(0.5 - o) / q for q in [p - err, p + err] for o in [odd - err, odd + err]]
    low, high = min(ratios), max(ratios)
    gap = [2 * asinh(low), 2 * asinh(high)]
    # First-branch measurement. The apparatus supplies 0 < Omega < pi/2.
    small = 0 if low <= 0 <= high else min(abs(low), abs(high))
    big = max(abs(low), abs(high))
    lo = (p - err) * (1 + small**2)
    hi = (p + err) * (1 + big**2)
    if hi >= 1:
        raise ValueError("Unresolved first branch")
    angle = [2 * asin(sqrt(lo)), 2 * asin(sqrt(hi))]
    g = [angle[0] / (2 * sqrt(1 + big**2)), angle[1] / (2 * sqrt(1 + small**2))]
    detunings = [x * y for x in (low, high) for y in g]
    # Low-energy to high-energy matrix unit: negative return phase.
    signed = None
    if low > 0 or high < 0:
        values = [-x / y for x in angle for y in gap]
        signed = [min(values), max(values)]
    return {
        "ratio": [low, high],
        "modular_gap": gap,
        "phase_magnitude": angle,
        "exchange": g,
        "detuning": [min(detunings), max(detunings)],
        "signed_step_if_resolved": signed,
        "held_two_visit": [4 * (p - err) * (1 - hi), 4 * (p + err) * (1 - lo)],
    }


def pairs(experiment):
    assert experiment["contacts"] == ["BK", "DL"]
    cases = []
    for case in experiment["cases"]:
        # No launch setting, field price, outside or second visit enters infer().
        estimated = [infer(p, o, 1e-10) for p, o, _ in case["early"]]
        first = estimated[0]["detuning"]
        second = estimated[1]["detuning"]
        W = float(Fraction(case["work"]))
        assert first[0] + second[0] <= W <= first[1] + second[1]
        for answer, (_, _, held) in zip(estimated, case["early"], strict=True):
            lo, hi = answer["held_two_visit"]
            assert lo <= held <= hi
        assert case["inputs"] == [["-2", "2"], ["2", "-2"]]
        j, k, x, y = map(int, case["outside"])
        assert (j, k) == (4, -4) and y == 0
        assert W == float(Fraction(j * x - k * y, 108))
        cases.append(
            {
                "launch": estimated,
                "outside_work": case["work"],
                "second_visit": [q[2] for q in case["early"]],
                "transfer_gap": 0,
            }
        )
    return cases


def make():
    d = read("rail_transfer")
    work = json.loads(SOURCE.read_bytes())
    assert work["release"] == d["source"]["release"]
    assert work["manifests"][d["source"]["run"]] == d["source"]["manifest_sha256"]
    return {
        "scope": "2a and 2b. G return on eleven homes. Separate isolated stocks BK and DL at their own launch and release appointments. No clock conversion between experiments.",
        "source": d["source"],
        "work_manifests": work["manifests"],
        "inputs": {
            "rail_transfer.json": digest(HERE / "rail_transfer.json"),
            "../../openwave/row_26/free_return.json": digest(SOURCE),
        },
        "panels": {n: compatible(d["panels"][n]) for n in "PQ"},
        "work": pairs(work),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
