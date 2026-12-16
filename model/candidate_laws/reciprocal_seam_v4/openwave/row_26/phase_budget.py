"""Exact timing budgets conditional on additive prompt echoes with ceiling bins."""

import json
from fractions import Fraction as F
from pathlib import Path

LIMIT = F(5, 10**6)
ERROR = F(1, 10**6)
OUT = Path(__file__).with_suffix(".json")


def width(n, m, top):
    """Supremum across two independently placed times in matching sub-bins."""
    y = 995 - F(1, m) if top else F(994)
    return 320 / y - (320 - F(1, n)) / (y + F(1, m))


def split(total, top, binary=False):
    sizes = [2**k if binary else k for k in range(total + 1)]
    return min(
        (width(n, m, top), n, m)
        for n, m in zip(sizes, reversed(sizes), strict=True)
        if n and m
    )


def floor_at(n, delta):
    """Uniform mean contrast delta, every adjacent duration at most five."""
    return (995 * n * delta - 1) / (995 * n - 1)


def shifts(trial):
    """Uniform contrast and the opposing end-link control at deficit .14."""
    p, q = (trial["end"][key] for key in ("live", "blank"))
    diff = sum(i * (a - b) for i, (a, b) in enumerate(zip(p, q, strict=True))) / F(199)
    loss = F(7, 50)
    return diff, (995 * diff - loss * (sum(p[1:]) - q[-1])) / (995 - loss)


def report():
    db = json.loads(OUT.with_name("wide_push.json").read_text(), parse_float=F)
    matched = {}
    for top in (True, False):
        cost = next(t for t in range(490, 500) if split(t, top)[0] <= LIMIT)
        matched["upper" if top else "worst"] = {
            "equal_bins": next(n for n in range(1, 300) if width(n, n, top) <= LIMIT),
            "optimal_split": list(split(cost, top)[1:]),
            "binary_split": list(split(16, top, True)[1:]),
        }
    rows = []
    for trial in db["trials"]:
        diff, ctrl = shifts(trial)
        rows.append(
            {
                "cells": trial["cells"],
                "phase": trial["phase"],
                "uniform": float(diff),
                "control": float(ctrl),
                "floor_8": float(floor_at(8, diff - 2 * ERROR)),
                "floor_32": float(floor_at(32, diff - 2 * ERROR)),
            }
        )
    return {
        "scope": "Conditional ceiling-bin precision, no observed sub-write phases",
        "manifest": db["manifest"],
        "matched": matched,
        "adjacent_caps": {"bins_full_span": 202, "trials": rows},
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
