"""Two paths, one sender. Bound the optical rate ratio using echo bins."""

import json
from math import exp, expm1, log, log1p
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
INPUT = OUT.parents[1] / "row_27" / "return_spacing.json"
RESOLUTION = 10**14


def arrivals(record, error=2e-6, threshold=5e-5):
    def first(x):
        for n, y in enumerate(x, 1):
            if abs(y) - error > threshold:
                return n
            if abs(y) + error >= threshold:
                raise ValueError("Undecided bin")
        raise ValueError("Unresolved echo")

    return [[first(path[k]) for k in ("first", "second")] for path in record["cases"]]


def sign(i, scale, gap, model):
    """Numerator at exp(h)=1+i/scale. Strictly negative below the positive endpoint."""
    a = scale + i
    if model == "difference":
        return a ** (gap + 1) - scale ** (gap - 1) * (a * a + a * scale + scale * scale)
    if model == "fixed":
        return a ** (gap + 1) - scale**gap * (a + scale)
    if model == "prompt":
        return a ** (gap + 1) * (a * a + a * scale + scale * scale) - scale**gap * (
            a**3 + a * a * scale + a * scale**2 + scale**3
        )
    raise ValueError(model)


def bound(gap, model):
    """Find the threshold efficiently and certify the final two signs in integers."""

    def f(h):
        z = exp(h)
        return (gap + 1) * h - log(
            dict(
                difference=z * z + z + 1,
                fixed=z + 1,
                prompt=(z**3 + z**2 + z + 1) / (z * z + z + 1),
            )[model]
        )

    a, b = 0, 2 / gap
    for _ in range(60):
        m = (a + b) / 2
        if f(m) > 0:
            b = m
        else:
            a = m
    i = int(expm1(a) * RESOLUTION)
    for j in (i - 1, i, i + 1):
        if sign(j, RESOLUTION, gap, model) < 0 < sign(j + 1, RESOLUTION, gap, model):
            h = log1p((j + 1) / RESOLUTION)
            return dict(
                case=model,
                lower_numerator=j,
                upper_numerator=j + 1,
                denominator=RESOLUTION,
                log_rate=h,
                period_ratio=exp(h * gap),
            )
    raise ArithmeticError("No bracket")


def echo(h, gap, age):
    """Stationary optical travel starting now or gap writes later, no latency."""
    return -log1p(exp(h * gap) * expm1(-h * age)) / h


def report():
    record = json.loads(INPUT.read_text())
    gap = record["sends"][1] - record["sends"][0]
    reads = arrivals(record)
    assert gap == 4096 and reads == [[2, 2], [4, 4], [4, 5]]
    controls = []
    for ratio in (1.2, 1.4):
        h = log(ratio) / gap
        controls.append(
            dict(
                period_ratio=ratio,
                first=[1.5, 3.25],
                second=[echo(h, gap, s) for s in (1.5, 3.25)],
            )
        )
    return dict(
        scope="Conditional exponential optical clock. Ordinary bins and a changed second launch.",
        observer=record["observer"],
        launches=record["sends"],
        bins=reads,
        bounds=[bound(gap, k) for k in ("difference", "fixed", "prompt")],
        controls=controls,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
