"""A common comparison removes both clock scores and their reset difference."""

from pathlib import Path
import json

import numpy as np

from ....unison_spindle import law as spindle
from . import native, regional, regional_work, reservoir

OUT = Path(__file__).with_suffix(".json")
BEFORE, AFTER = "clock_before_read", "clock_after_reset"
SCALE = 10**9
# Allow 1e-7 absolute uncertainty in each contrast around the rounded inputs.
EPS = 100


def check_hands():
    """Cross-check both local generator forecasts in the transported block basis."""

    def mean(columns):
        return (
            np.einsum("...ij,ik,...kj->...", columns.conj(), spindle.G, columns).real
            / 2
        )

    base = mean(native.free(0))
    np.testing.assert_allclose(base, mean(native.free(1)), atol=1e-12, rtol=0)
    for _, (i, t, h) in reservoir.load():
        rot, groups = native.paths(
            i, t["lab"][0], regional.read.words(i)[0], t["lo"][0], t["hi"][0]
        )
        ask = np.zeros(80, bool)
        for group in groups:
            ask[list(group)] = True
        before = mean(rot @ native.free(1)) - base
        predicted = regional_work.record_scores(i, t, h)["home"]
        np.testing.assert_array_equal(ask, h[0] != 0)
        np.testing.assert_allclose(predicted[BEFORE], before, atol=1e-12, rtol=0)
        np.testing.assert_allclose(
            predicted[AFTER], np.where(ask, 0, before), atol=1e-12, rtol=0
        )


def rounded(values):
    return [round(float(x) * SCALE) for x in values]


def cross(a, b):
    return [a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def separate(scores, targets):
    """Use integer products. Recompute the normal under perturbations of both hands."""
    source = {
        k: rounded((scores["9_to_5"][k][1], *scores["5_to_21"][k][:2]))
        for k in scores["9_to_5"]
    }
    a, b = source[AFTER], source[BEFORE]
    delta = source["reset_delta"]
    if any(abs(x - y - d) > 1 for x, y, d in zip(a, b, delta, strict=True)):
        raise ValueError("reset is not the clock difference")
    n = cross(a, b)
    dn = 2 * EPS * (max(map(abs, a)) + max(map(abs, b)) + EPS)
    if min(n) <= dn or dot(n, a) or dot(n, b):
        raise ValueError("unstable clock elimination")

    def error(v):
        # Bound |(n+dn).(v+dv) - n.v| for componentwise errors.
        return sum(n) * EPS + dn * (sum(map(abs, v)) + 3 * EPS)

    residuals = {}
    for k, v in source.items():
        if k in (BEFORE, AFTER, "reset_delta"):
            continue
        if dot(n, v) <= error(v):
            raise ValueError(("source sign", k))
        residuals[k] = dot(n, v) / (n[-1] * SCALE)
    tests = {}
    for k, v in targets.items():
        gap = -dot(n, v) - error(v)
        if gap <= 0:
            raise ValueError(("entropy sign", k))
        tests[k] = dict(
            projection=dot(n, v) / (n[-1] * SCALE),
            min_max_error=gap / ((sum(n) + 3 * dn) * SCALE),
        )

    return dict(
        columns=source,
        normal=[x / n[-1] for x in n],
        source_projections=residuals,
        targets=tests,
    )


def report():
    check_hands()
    data = regional.report()
    inner, outer = (data["regions"][key] for key in ("0.4", "0.58"))
    targets = {
        k: rounded(
            (
                outer[k]["slopes"]["9_to_5"],
                inner[k]["slopes"]["5_to_21"],
                outer[k]["slopes"]["5_to_21"],
            )
        )
        for k in ("words_and_orientations", "before_hand", "recorded", "calibrated")
    }
    return dict(
        receipt=data["receipt"],
        scale=SCALE,
        tolerance=EPS,
        entropy=targets,
        comparisons={
            key: separate(s, targets) for key, s in regional_work.report().items()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
