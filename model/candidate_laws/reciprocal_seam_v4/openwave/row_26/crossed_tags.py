"""Six readings in a supplied static geometry. No physical timing data are assumed."""

import json
from math import atanh, exp, log, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import sky_tensor

OUT = Path(__file__).with_suffix(".json")
U, V = 0.25, 0.5
SENDS = -0.168, -0.166, -0.167
# Local scale and origin. The two clocks never exchange their zero settings.
CLOCKS = (1.25, 0.375), (0.75, -0.625)
D = atanh(V) - atanh(U)
HU, HV = 1 - U**2, 1 - V**2
J = log(V * sqrt(HU) / (U * sqrt(HV)))
C = 1 / HV - 1 / HU - D / (U * HU)
STEP = 1 / 4096


def records(t, a, b, drift=(0, 0), clocks=CLOCKS, sends=SENDS):
    """Simulate direct tags. The reverse emission needs no incoming trigger."""

    def lapse2(r):
        return 1 - r * r - 2 * t * a / r

    def flight(r):
        F = 1 - r * r - 2 * t * (b + (a - b) * r * r) / r
        return 1 / sqrt(F * lapse2(r))

    delay = quad(flight, U, V, epsabs=1e-13, epsrel=1e-13)[0]

    def stamp(index, r, when):
        scale, origin = clocks[index]
        return origin + scale * exp(t * drift[index]) * sqrt(lapse2(r)) * when

    s1, s2, back = sends
    return dict(
        Xsend1=stamp(0, U, s1),
        Xsend2=stamp(0, U, s2),
        Xrecv=stamp(0, U, back + delay),
        Ysend=stamp(1, V, back),
        Yrecv1=stamp(1, V, s1 + delay),
        Yrecv2=stamp(1, V, s2 + delay),
    )


def compare(Xsend1, Xsend2, Xrecv, Ysend, Yrecv1, Yrecv2):
    k = (Yrecv2 - Yrecv1) / (Xsend2 - Xsend1)
    H = ((Xrecv - Xsend1) + (Yrecv1 - Ysend) / k) / 2
    return k, H


def slopes(a, b, drift=(0, 0), **options):
    def central(t):
        hi = compare(**records(t, a, b, drift, **options))
        lo = compare(**records(-t, a, b, drift, **options))
        return [log(x / y) / (2 * t) for x, y in zip(hi, lo, strict=True)]

    wide, narrow = central(STEP), central(STEP / 2)
    z, rate = [(4 * y - x) / 3 for x, y in zip(wide, narrow, strict=True)]
    return z, D * rate


def inferred(z, b):
    a = 5 * z / 8
    return a, (b - C * a) / J - a


def forecast(width, shift):
    """Enclose every signed trial bin on the full blank scheduling rectangle."""
    N = sky_tensor.N
    sign = sky_tensor.sign
    E = float(sky_tensor.moments(width, shift)[1])
    i, _ = sign.shape(width, N, shift)
    # Include the extra stops at each end of sign.trials and their full bins.
    left = sign.ORIGIN + (int(i[0]) - 1.5) / N
    right = sign.ORIGIN + (int(i[-1]) + 1.5) / N
    first, last = min(SENDS), max(SENDS) + D
    return dict(
        width=width,
        shift=shift,
        energy=E,
        z_times_eta=2 * E / 5,
        b_times_eta=(2 * J + C) * E / 4,
        guarded_bins=[left, right],
        lower_margin=left - exp(last - atanh(U)) / 2,
        upper_margin=exp(first + atanh(U)) / 2 - right,
    )


def report():
    controls = []
    for a, b, dx, dy in (
        (1, 1, 0, 0),
        (-1, -1, 0, 0),
        (1, -1, 0, 0),
        (0, 0, 0, 0),
        (0, 0, (2 * J + C) / D, (2 * J + C) / D + 8 / 5),
    ):
        z, rate = slopes(a, b, (dx, dy))
        controls.append(
            dict(
                A=a,
                B=b,
                log_clock_drift=[dx, dy],
                z=z,
                b=rate,
                apparent_AB=inferred(z, rate),
            )
        )
    return dict(
        scope="Conditional radial timing simulation. Only the sign energies use v4 guide trials.",
        radii=[U, V],
        sends=SENDS,
        clocks=CLOCKS,
        d=D,
        J=J,
        C=C,
        step=STEP,
        blank=records(0, 0, 0),
        positive=records(STEP, 1, 1),
        negative=records(-STEP, 1, 1),
        comparisons=controls,
        N=sky_tensor.N,
        forecasts=[
            forecast(w, s)
            for w, s in ((1 / 80, 0), (1 / 160, 0), (1 / 80, -1 / 32), (1 / 80, 1 / 32))
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
