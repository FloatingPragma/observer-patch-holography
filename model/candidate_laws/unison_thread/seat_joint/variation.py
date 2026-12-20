"""A retrospective phase variation at fixed winner, gain, clock order and statistical radius."""

from math import log, log1p
import json
from scipy.stats import binomtest, fisher_exact

from . import extension, phase, read


def divergence(p, r):
    return p * log(p / r) + (1 - p) * log((1 - p) / (1 - r))


def report():
    table = phase.report()["table"]
    # Two negative phases on the original mask 4. Chosen after the data.
    # Use simultaneous intervals on all ten arms and allow all 45 contrasts.
    old, lo, hi = [table[i] for i in (0, 5, 3)]
    read.check(old["phase"] > 0 and lo["phase"] < 0 and hi["phase"] < 0, "directions")
    bounds = [
        list(binomtest(t["yes"], t["n"]).proportion_ci(0.995)) for t in (old, lo, hi)
    ]
    p0, a, b = [t["probability"] for t in (old, lo, hi)]

    def mean(t):
        return 0.5 * (p0 + (1 - t) * a + t * b)

    base = mean(0.5)

    def logodds(p):
        return log1p(-p) - log(p)

    def slope(p, x, y):
        return (y - x) * logodds(p) / 8

    below, above = [
        (2 * bounds[0][i] + bounds[1][i] + bounds[2][i]) / 4 for i in (0, 1)
    ]
    read.check(0 < below < above < 0.5 and bounds[2][0] > bounds[1][1], "unresolved")
    ci = [
        slope(above, bounds[1][1], bounds[2][0]),
        slope(below, bounds[1][0], bounds[2][1]),
    ]
    fisher = fisher_exact([[r["yes"], r["n"] - r["yes"]] for r in (lo, hi)]).pvalue

    def row(t):
        p = mean(t)
        change = (extension.entropy(p) - extension.entropy(base)) / 4
        price = (p - base) * logodds(base) / 4
        gap = divergence(p, base) / 4
        read.agree(price - change, gap)
        return dict(
            t=t,
            p=p,
            entropy_change=change,
            reference_surprise_change=price,
            relative_entropy=gap,
        )

    return dict(
        settings=[old["phase"], lo["phase"], hi["phase"]],
        positives=[r["yes"] for r in (old, lo, hi)],
        simultaneous=bounds,
        p_at_half=base,
        band=[below, above],
        slope=slope(base, a, b),
        slope_band=ci,
        fisher=float(fisher),
        adjusted_45=min(1, float(fisher) * 45),
        changes=[row(t) for t in (0, 0.25, 0.5, 0.75, 1)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
