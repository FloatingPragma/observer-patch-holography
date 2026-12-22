"""Measure the modular score and booked-action fluctuations of independent cap preparations."""

import argparse
import hashlib
import math
from pathlib import Path
import sys

import numpy as np

from review import HERE, ROOT, receipt

sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE.parent))
from work import dot_negative, signed_axis  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402

SIZES = (1, 2, 4, 8, 16)
N = 2**28
BASE = np.array([4, 2, 2, 1]) / 9
DIRECTION = np.array([1, -1, -1, 1])
PAIRS = [(0, 1), (0, 2), (1, 1), (1, 2)]
MOVED = 1 / 24
LOG2 = math.log(2)


def settings():
    angle, _, _, modes = signed_axis((0, 1))
    signs = [dot_negative(modes[:, a], modes[:, b]) for a, b in PAIRS]
    np.testing.assert_allclose(signs, [0.5, 0.5, 0, 0.5], atol=3e-15)
    # An eigenline remains the same physical line on either recorded outcome.
    # This establishes the reduction to observable signs and line labels.
    worst = 0.0
    for column in modes.T:
        vector = np.r_[column, np.zeros(3)]
        effect = np.outer(vector, vector.conj())
        for contrast in (0.0, math.sqrt(2)):
            out = candidate.channel(candidate.seam_kraus((0, 1), contrast), effect)
            worst = max(worst, abs(1 - candidate.probability(out, effect)))
    assert worst < 2e-14
    return angle, np.round(signs, 14), worst


def measure(rng, transfer, signs):
    # A bucket gives the number of preparations with the same pair of readouts
    # (middle coincidences, total booked signed action). Each preparation receives
    # a fresh source and a fresh comparison on every independent cap.
    counts = {(0, 0): N}
    panels = {}
    for size in range(1, max(SIZES) + 1):
        expanded = {}
        for (middle, action), n in sorted(counts.items()):
            for idx, m in enumerate(rng.multinomial(n, BASE + transfer * DIRECTION)):
                fired = int(rng.binomial(m, signs[idx]))
                left, right = PAIRS[idx]
                mtotal = middle + int(left == right)
                shift = left + right - 2
                for act, num in ((action, int(m) - fired), (action + shift, fired)):
                    if num:
                        expanded[(mtotal, act)] = expanded.get((mtotal, act), 0) + num
        counts = expanded
        if size in SIZES:
            panels[str(size)] = [[m, w, n] for (m, w), n in sorted(counts.items())]
    return panels


def estimate(hist, k):
    table = np.array(hist, dtype=np.float64)
    m, w, n = table.T
    assert int(sum(n)) == N
    probability = n / N
    collar = float(-LOG2 * (probability @ m))
    mean = float(probability @ w)
    second = float(probability @ (w * w))
    var = second - mean**2
    # 2 labs × 5 sizes × 2 arms × 3 scalar means; 99% simultaneous coverage.
    eps = math.sqrt(math.log(2 * 60 / 0.01) / (2 * N))
    dm, ds = 2 * k * eps, k * k * eps
    low, hi = mean - dm, mean + dm
    low_sq = 0 if low <= 0 <= hi else min(low * low, hi * hi)
    v_lo = max(0.0, second - ds - max(low * low, hi * hi))
    v_hi = second + ds - low_sq
    return dict(
        collar=[collar, collar - k * LOG2 * eps, collar + k * LOG2 * eps],
        mean_action=[mean, low, hi],
        variance=[var, v_lo, v_hi],
        sd=[math.sqrt(max(0, var)), math.sqrt(v_lo), math.sqrt(v_hi)],
    )


def differences(arms, k):
    estimates = [estimate(a[str(k)], k) for a in arms]
    observed = {}
    ideal = dict(
        collar=k * LOG2 * 2 * MOVED,
        mean_action=0.0,
        variance=2 * k * MOVED,
        sd=math.sqrt(k) * (math.sqrt(0.25 + MOVED) - math.sqrt(0.25 - MOVED)),
    )
    for name, prediction in ideal.items():
        lo, high = [v[name] for v in estimates]
        values = [high[0] - lo[0], high[1] - lo[2], high[2] - lo[1]]
        assert values[1] <= prediction <= values[2]
        observed[name] = values
    return dict(observed=observed, exact=ideal)


def run():
    angle, signs, residual = settings()
    results = []
    for seed in (190929001, 190929002):
        rng = np.random.default_rng(seed)
        arms = [measure(rng, t, signs) for t in (-MOVED, MOVED)]
        results.append(
            dict(
                seed=seed,
                raw_histograms=arms,
                arm_differences={str(k): differences(arms, k) for k in SIZES},
            )
        )
    return dict(
        n_per_arm=N,
        source_transfers=[-MOVED, MOVED],
        native_angle=angle,
        native_line_residual=residual,
        law_sha256=hashlib.sha256(Path(candidate.__file__).read_bytes()).hexdigest(),
        design_sha256=hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        laboratories=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = run()
    receipt("product-caps.json", result, cli.parse_args().write)
    for k, r in result["laboratories"][1]["arm_differences"].items():
        print(
            "Independent caps",
            k,
            "collar",
            r["observed"]["collar"],
            "variance",
            r["observed"]["variance"],
        )
