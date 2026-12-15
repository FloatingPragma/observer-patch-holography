"""One prompt echo threshold per surveyed rim, in a conditional stationary chart."""

from hashlib import sha256
import json
from math import sin, sqrt
from pathlib import Path

from flint import arb, ctx
from scipy.integrate import quad

from . import shell_readout as source

OUT = Path(__file__).with_suffix(".json")
U, W, V = source.RIMS
B = 1 / 8
L = V - W


def cost(r):
    return 1 / (r * (1 - r * r))


def c2(r):
    return 1 - B**2 * (1 / r**2 - 1)


def blank(r, origin=W):
    lo, hi = sorted((origin, r))
    time = quad(lambda y: 1 / ((1 - y * y) * sqrt(c2(y))), lo, hi)[0]
    angle = quad(lambda y: B / (y * y * sqrt(c2(y))), lo, hi)[0]
    return time, angle


def slopes(r, mass, lapse):
    """Fixed areal shell. Return radial time and the one oblique yes probability."""

    def shift(y, c):
        return (c * mass(y) * cost(y) - (lapse(y) - lapse(W)) / c) / (1 - y * y)

    lo, hi = sorted((W, r))
    j = quad(lambda y: shift(y, 1), lo, hi)[0]
    k = quad(lambda y: shift(y, sqrt(c2(y))), lo, hi)[0]
    return j, -sin(blank(r)[1]) * k / (2 * B)


def invert(r, dr_j, dr_k):
    """From dJ/dr and dK/dr to m and n normalized to n(W)=0."""
    c = sqrt(c2(r))
    a = (1 if r > W else -1) * (r / B) ** 2
    return a * (dr_j - c * dr_k) / cost(r), a * c * (c * dr_j - dr_k)


def taps(x, s):
    """A'/x, B'/x of the two primitive weights for one release mean."""
    r = W + s * L * x
    h = 1 - r * r
    y = 1 - x
    w = 140 * x**2 * y**3 / L
    wp = s * 420 * x * y**2 * (1 - 2 * x) / L**2
    wpp = 840 * y * (1 - 5 * x + 5 * x * x) / L**3
    f = -(2 * r - 4 * r**3) * w - r * r * h * wp
    df = -(2 - 12 * r * r) * w - (4 * r - 8 * r**3) * wp - r * r * h * wpp
    p, dp = 2 * r**3 * w, 6 * r * r * w + 2 * r**3 * wp
    c = c2(r) ** 0.5
    dc = B**2 / (c * r**3)
    a, da = (r / B) ** 2, 2 * r / B**2
    return (
        da * (c * c * f + p) + a * (2 * c * dc * f + c * c * df + dp),
        -(da * c + a * dc) * (f + p) - a * c * (df + dp),
    )


def limits(s):
    """Interval upper bounds on the absolute-error multipliers."""
    n = 1024
    with ctx.workprec(100):
        a = b = arb(0)
        for j in range(n):
            x = arb((j + 0.5) / n, 0.5 / n)
            r = W + s * L * x
            u, v = taps(x, s)
            a += abs(x * u) * L / n
            # sin(theta) >= .98 B L x / (r W).
            b += abs(v) * 2 * r * W / (arb(98) / 100 * n)
        return [int(t.upper().ceil().unique_fmpz()) for t in (a, b)]


def report():
    raw = source.OUT.read_bytes()
    targets = [row["energy_from_stress"] / 4 for row in json.loads(raw)["predictions"]]
    records = []
    for r in (U, V):
        t, angle = blank(r)
        j, p = slopes(r, lambda _: 1, lambda y: -cost(y))

        # Opposing variations have the same radial record or the same threshold bit.
        def bump(y):
            return ((y - W) / L) ** 2

        def extra(y):
            return cost(y) * bump(y)

        radial = slopes(r, bump, extra)
        tilted = slopes(r, bump, lambda y: c2(y) * extra(y))
        records.append(
            dict(
                radius=r,
                blank_round_trip=2 * t,
                blank_angle=angle,
                blank_yes=sin(angle / 2) ** 2,
                per_unit=[j, p],
                eta_slopes=[[q * j, q * p] for q in targets],
                radial_null_delta_yes=radial[1],
                oblique_null_delta_radial=tilted[0],
                mean_error_ceiling=limits(1 if r > W else -1),
            )
        )
    return dict(
        scope="Conditional predictions. No calibrated radial or angular bits on v4.",
        source_sha256=sha256(raw).hexdigest(),
        radii=[U, W, V],
        impact=B,
        inner_replacement_max_round_trip=2 * blank(W + 1 / 128, U)[0],
        eta_strength=targets,
        bands=records,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
