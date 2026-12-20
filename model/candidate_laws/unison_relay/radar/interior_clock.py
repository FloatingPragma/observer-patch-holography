"""Conditional prediction, no new simulation. Wall times in matched optical metrics."""

from math import acos, log1p, floor
import json
from .optical import A, B, Q


def comparison(q, eta, s=16.0):
    u = (2 + B) / 3
    f = 1 + q * (u - B)
    slope = eta * (1 - u) * (u - B) ** 2 / 18
    delay = A * (acos(B) - acos(u))
    fraction = slope * s / f
    before = -log1p(-fraction) / slope if slope else s / f
    after = log1p(fraction) / slope if slope else s / f
    difference = before - after
    return dict(
        q=q,
        eta=eta,
        cosine=u,
        delay=delay,
        span=2 * (s + delay),
        before=before,
        after=after,
        difference=difference,
        max_timestamp_error=abs(difference) / 4,
        integer_durations=[-floor(0.5 - before), floor(0.5 + after)],
    )


def report():
    return [comparison(q, eta) for q in (0, Q) for eta in (-0.01, 0, 0.01)]


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
