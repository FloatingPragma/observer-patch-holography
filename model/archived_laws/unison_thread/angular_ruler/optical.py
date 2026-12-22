"""Geometric follow-up. A single regular focusing pencil cannot have a valley."""

import json
from pathlib import Path
import numpy as np

from ..compass import late, late_check, archive
from . import collect, read

TAIL = 1 / 900
PLAN = Path(__file__).with_name("OPTICAL_PLAN.md")


def contrast(outside, inside):
    a = np.asarray(outside, dtype=float)
    b = np.asarray(inside, dtype=float)
    return np.maximum(0, a - b) / np.where(a + b > 0, a + b, 1.0)


def sharp(r):
    """Least uniform relative error for a unimodal fit."""
    left = np.maximum.accumulate(r)
    right = np.maximum.accumulate(r[::-1])[::-1]
    rim = np.minimum(left, right)
    gap = contrast(rim, r)
    mid = int(gap.argmax())
    i = int(r[: mid + 1].argmax())
    j = mid + int(r[mid:].argmax())
    eps = gap[mid]
    feasible = (1 - eps) * rim
    peak = int(r.argmax())
    if not (
        (feasible <= (1 + eps) * r + 1e-12).all()
        and (np.diff(feasible[: peak + 1]) >= 0).all()
        and (np.diff(feasible[peak:]) <= 0).all()
    ):
        raise ValueError("failed attaining sequence")
    return [i, mid, j], float(eps)


def choose(q):
    """Use only prior templates, with fixed powers of two as window widths."""
    w = 1
    best = None
    while 3 * w <= len(q):
        avg = np.lib.stride_tricks.sliding_window_view(q, w).mean(1)
        # The difference divided by summed errors increases with the
        # smaller flank, for either sign. Prefix and suffix maxima suffice.
        lo = np.maximum.accumulate(avg)
        hi = np.maximum.accumulate(avg[::-1])[::-1]
        for j in range(w, len(avg) - w):
            flank = min(lo[j - w], hi[j + w])
            score = np.sqrt(w) * (np.sqrt(6 + 4 * flank) - np.sqrt(6 + 4 * avg[j])) / 4
            i = int(avg[: j - w + 1].argmax())
            k = j + w + int(avg[j + w :].argmax())
            candidate = (score, -w, -i, -j, -k)
            if best is None or candidate > best:
                best = candidate
        w *= 2
    score, w, *neg = best
    return -w, [-a for a in neg], float(score)


def bound(power, n, side):
    data = late.interval(power, 3 * n, n, tail=TAIL)
    low, high = data["lower"], data["upper"]
    value = 4 * (low if side == "lower" else high)
    p = late_check._tails(power / 3, 3 * n, n * value / 2)[int(side == "lower")]
    if value:
        np.testing.assert_allclose(p, TAIL, atol=1e-10, rtol=0)
    elif p < TAIL if side == "lower" else p > TAIL:
        raise ArithmeticError("wrong confidence endpoint")
    return float(value)


def compare(x, y):
    q = (x * x).sum(1) / 3
    r = read.polar(np.sqrt(q))
    idx, eps = sharp(r)
    width, pos, score = choose(q)
    bounds = []
    power = []
    for i, p in enumerate(pos):
        v = float((y[p : p + width] ** 2).sum())
        power.append(v / 3)
        bounds.append(bound(v, width, "upper" if i == 1 else "lower"))
    radius = read.polar(np.sqrt(bounds))
    e = float(contrast(min(radius[0], radius[2]), radius[1]))
    return dict(
        template=dict(
            labels=[k + late.FIRST for k in idx], radius=r[idx].tolist(), error=eps
        ),
        meter=dict(
            first=[k + late.FIRST for k in pos],
            width=width,
            score=score,
            stat=power,
            bounds=bounds,
            lower_gap=min(bounds[0], bounds[2]) - bounds[1],
            radius=radius.tolist(),
            error_lower=e,
        ),
    )


def report():
    return dict(
        plan=archive.digest(PLAN),
        input=archive.digest(collect.VIEW / "hashes.json"),
        one_sided=TAIL,
        starts={k: compare(x, y) for k, x, y, *_ in collect.inputs()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
