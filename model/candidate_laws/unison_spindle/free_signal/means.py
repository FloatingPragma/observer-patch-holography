"""Conditional mean tests that need only bounded answers and predictable settings."""

from math import log
import json
import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp

from . import read

SUPPORT = np.arange(-14, 15) / 4
STAKE = np.array([0.01, 0.03, 0.1, 0.2])


def evidence(freq, m, side):
    """Positive side tests means at most m. Negative side tests means at least m."""
    return float(
        logsumexp(np.log1p(STAKE[:, None] * side * (SUPPORT - m)) @ freq)
        - log(len(STAKE))
    )


def report(freq):
    n = sum(freq)

    def bound(side):
        def f(m):
            return evidence(freq, m, side) - read.CUT

        # None means no bound in the window. Report a boundary if the
        # complete window is excluded on this side.
        if f(-0.5 * side) < 0:
            return None
        if f(0.5 * side) > 0:
            return 0.5 * side
        return float(brentq(f, -0.5, 0.5))

    return dict(
        n=n,
        mean=float(SUPPORT @ freq / n) if n else None,
        low=bound(1),
        high=bound(-1),
        over_zero=evidence(freq, 0, 1),
    )


def panel(entry):
    return {
        key: {k: report(row[k]) for k in ("signal", "bias") if k in row}
        for key, row in entry["groups"].items()
    }


def run():
    source = json.loads((read.HERE / "read.json").read_bytes())
    panels = {k: panel(v) for k, v in source["panels"].items()}
    counts = {}
    for level in panels:
        entries = [
            r["groups"] for k, r in source["cases"].items() if k.startswith(level)
        ]

        def resolved(seq):
            return sum(bool(x >= read.CUT) for x in seq)

        counts[level] = dict(
            cases=len(entries),
            arrival=resolved(r["all"]["arrive"] for r in entries),
            opposite_launch=resolved(r["all"]["reverse"] for r in entries),
            blank=resolved(r["all"]["blank"] for r in entries),
            signal_mean=resolved(evidence(r["all"]["signal"], 0, 1) for r in entries),
            tilt=resolved(r["unequal"]["fair"] for r in entries),
            reverse_tilt=resolved(r["unequal"]["opposite"] for r in entries),
            lower_tilt_mean=resolved(
                evidence(r["unequal"]["bias"], 0.15, -1) for r in entries
            ),
        )
    return dict(
        counts=counts,
        panels=panels,
        L3={k: panel(v) for k, v in source["cases"].items() if k.startswith("L3-")},
    )


if __name__ == "__main__":
    (read.HERE / "means.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
