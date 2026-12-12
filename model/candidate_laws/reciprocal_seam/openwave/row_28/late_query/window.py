"""Synthetic integrated record production on an expanding flat dust/vacuum branch."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from model.cosmology import C, PI, PIXEL_AREA, PLANCK_LENGTH

HERE = Path(__file__).resolve().parent


def infer(first_four):
    """Exact rational recurrence coefficient and held prediction. No scale inputs."""
    if len(first_four) != 4 or min(first_four) < 0:
        raise ValueError("Need four nonnegative integrated weights")
    a, b, c, d = map(Q, first_four)
    x, y, z = b - a, c - b, d - c
    if not (0 < x < y < z):
        raise ValueError("Expanding branch needs positive, increasing increments")
    k = (x + z) / (2 * y)
    if k < 1:
        raise ValueError("Negative third difference")
    # Dust contributes a nonnegative coefficient to the decreasing exponential
    # of the volumes. Thus y/x >= exp(3hΔ), with equality in pure vacuum.
    if (y / x + x / y) / 2 < k:
        raise ValueError("Increments exclude nonnegative dust on this branch")
    return k, d + 2 * k * z - y


def rate(k, duration):
    """Nonnegative vacuum rate. Keep enough precision for very small excesses."""
    if duration <= 0 or k < 1:
        raise ValueError("Need positive proper duration and k >= 1")
    with localcontext() as ctx:
        small = Q(k) - 1
        ctx.prec = 45 + max(0, len(str(small.denominator)) - len(str(small.numerator)))
        u = D(small.numerator) / D(small.denominator)
        return (1 + u + (u * (u + 2)).sqrt()).ln() / (3 * D(duration))


def examples():
    # Integrated weights with q=exp(3hΔ)=2. See WINDOWS.md for the offset.
    return {
        "vacuum": [128 * 2**j for j in range(5)],
        "dust_vacuum": [17 + 1024 * 2 ** (j + 1) + 256 // 2**j for j in range(5)],
        "dust": [3 * (j + 1) ** 2 + 3 * (j + 1) + 1 for j in range(5)],
    }


def sensitivity(ticks):
    """Conditional h from the calibrated whole-horizon branch, outside infer()."""
    with localcontext() as ctx:
        ctx.prec = 255
        h_tick = (4 * PI / (D(20 * 4**202) * PIXEL_AREA)).sqrt()
        x = 3 * ticks * h_tick
        growth = x.exp() - 1
        excess = (x.exp() + (-x).exp()) / 2 - 1
        if not (x < growth < x + x * x and x * x / 2 <= excess < x * x):
            raise ArithmeticError("Insufficient precision")
        return {
            "proper_ticks": ticks,
            "duration_seconds": f"{ticks * PLANCK_LENGTH / C:.12E}",
            "three_h_delta": f"{x:.12E}",
            "pure_vacuum_growth_fraction": f"{growth:.12E}",
            "recurrence_k_minus_one": f"{excess:.12E}",
            "third_difference_over_middle_increment": f"{2 * excess:.12E}",
        }


def report():
    controls = {}
    for label, windows in examples().items():
        k, forecast = infer(windows[:4])
        if forecast != windows[4] or k != (1 if label == "dust" else Q(5, 4)):
            raise ArithmeticError("Synthetic control failed")
        controls[label] = dict(
            windows=windows,
            k=str(k),
            h_delta=f"{rate(k, 1):.16f}",
            predicted_fifth=int(forecast),
            held_error=windows[4] - int(forecast),
        )
    k, forecast = infer(examples()["dust_vacuum"][:4])
    altered = examples()["dust_vacuum"][4] + 1
    return dict(
        scope="Synthetic exact weights. Conditional sensitivity only.",
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        controls=controls,
        changed_fifth=dict(reading=altered, residual=int(altered - forecast)),
        level_202_sensitivity=[sensitivity(n) for n in (7904, 7904 // 5)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
