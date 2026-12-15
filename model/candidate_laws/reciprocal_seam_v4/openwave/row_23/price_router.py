"""Angular access to the odd price of a stored equal-charge pulse."""

from math import acos, asin, ceil, comb, cos, sin, sqrt
import json
from pathlib import Path

from scipy.optimize import brentq

from ..row_26 import mark_dark as source

OUT = Path(__file__).with_suffix(".json")


def angle(g):
    return asin(sqrt(2 * g * (1 - g)))


def threshold(k, share=1.0):
    """Exact count in the forward matched-turn model, up to ceiling arithmetic."""
    if k < 2 or not 0 < share <= 1:
        raise ValueError("At least two addresses and a fraction in (0,1] required")
    d = ceil(asin(sqrt(share)) / angle(1 / k))
    x = sin(asin(sqrt(share)) / d) ** 2
    # Solve 2 g (1-g)=x on [0,1/2] without cancellation.
    return d, x / (1 + sqrt(max(0, 1 - 2 * x)))


def focus(k):
    """Address a unique odd output before an additional fringe comparison."""
    d = ceil(acos(sqrt(1 / k)) / angle(1 / k))
    fraction = brentq(
        lambda x: d * angle(x / k) - acos(sqrt(x / k)), 0.0, 1.0, xtol=1e-15
    )
    return d, fraction / k


def phases(g):
    a = 1 - (1 + 1j) * g
    c = g - 1j * (1 - g)
    diffuser = a / c
    turn = -(1 + 1j) * diffuser * sqrt(g * (1 - g))
    correct = (turn / abs(turn)).conjugate() * a / abs(a)
    return diffuser, correct


def apply(k, m, focus_clock=False, share=1.0, drift=0.0):
    """Two-dimensional path update conditional on m odd answers."""
    d, g = focus(k) if focus_clock else threshold(k, share)
    diffuser, correct = phases(g)
    diffuser *= complex(cos(drift), sin(drift))
    z = m * g
    if z == 0:
        return 0.0
    y = sqrt(z * (1 - z))
    u, v = 1.0, 0j
    for _ in range(d):
        h = (1 + 1j) * (z * u + y * v)
        w = (1 + 1j) * (y * u + (1 - z) * v)
        u, v = u - h, diffuser * (v - w)
    if not focus_clock:
        return abs(v) ** 2
    return abs(sqrt(z) * u + sqrt(1 - z) * correct * v) ** 2


def fringe(k, t, odd, b):
    """One independent fair path choice per pair. Include multiple odd paths."""
    p = t * odd / (k + t * b)
    return 1 - (1 + 1j) * sum(
        comb(k, m) * p**m * (1 - p) ** (k - m) * apply(k, m, True)
        for m in range(1, k + 1)
    )


def report():
    k = 64
    output = []
    data = json.loads(source.OUT.read_bytes())
    for row in data["runs"]:
        n = row["sweeps"]
        if n not in (960, 10240):
            continue
        b = row["occupied_slope"]
        # Half the B sum because the addressed path is E or D with equal odds.
        odd = 8 * sum(row["dark_slopes"]) - b / 2
        z = fringe(k, 1.0, odd, b)
        output.append(
            dict(
                n=n,
                width=row["width"],
                clock_phase_slope=-odd,
                contact_energy=2 * n * odd,
                sign_energy=row["signs"] / 2,
                fringe_t1=[z.real, z.imag],
                fringe_loss_bound_t1=odd * b / k + odd**2,
            )
        )
    return dict(
        scope="Conditional coherent router, forward B turns. No proper-time normalization.",
        pairs=k,
        control_turns=threshold(k)[0],
        one_odd_dark=round(apply(k, 1), 12),
        one_odd_seen_by_clock=round(apply(k, 1, True), 12),
        one_odd_with_plate_error=apply(k, 1, True, drift=0.1),
        counts=[
            dict(
                pairs=q,
                coincidence=threshold(q, 1 / 16)[0],
                full=threshold(q)[0],
                clock=focus(q)[0] + 1,
            )
            for q in (k, 960**4, 10240**4)
        ],
        runs=output,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
