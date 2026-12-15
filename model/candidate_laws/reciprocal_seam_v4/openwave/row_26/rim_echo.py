"""Two weighted echo tests and synthetic independent sign controls."""

from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
from numpy.polynomial.legendre import leggauss

from . import shell_readout as source

OUT = Path(__file__).with_suffix(".json")
U, V = 0.25, 0.5
L = V - U
C = 25 / 9


def weights(r):
    """Values and radial derivatives of A,B in each mean ∫ A m + B D."""
    x = (r - U) / L
    w = 6 * x * (1 - x) / L
    dw = 6 * (1 - 2 * x) / L**2
    a = L * x * (1 - x) / (4 * C * r)
    da = (1 - 2 * x) / (4 * C * r) - a / r
    return (
        (2 * (1 - x) * w, 0, 2 * (1 - x) * dw - 2 * w / L, 0),
        (w * (1 - a), w * a, dw * (1 - a) - w * da, dw * a + w * da),
    )


def taps(r):
    """P and J weights after integration by parts."""
    h = 1 - r * r
    for a, b, da, db in weights(r):
        c = 2 - 1 / h
        w = a - c * b
        dw = da - c * db + 2 * r * b / h**2
        yield (
            -(h**2) * (6 + 7 * r * r) * w / (6 * r)
            - h**3 * dw / 2
            + 3 * r * h**2 * w
            - r * h * b / 2,
            h**3 * w / (3 * r),
        )


def amplification(n=512):
    """Interval upper integrals of absolute response to P and J errors."""
    with ctx.workprec(96):
        sums = [[arb(0), arb(0)] for _ in range(2)]
        for i in range(n):
            r = arb(U + (i + 0.5) * L / n, L / (2 * n))
            for slot, pair in zip(sums, taps(r), strict=True):
                for j, value in enumerate(pair):
                    slot[j] += abs(value) * L / n
        return [[int(y.upper().ceil().unique_fmpz()) for y in x] for x in sums]


def target(r):
    """Return-coefficient changes for a unit constant extra mass and release."""
    h = 1 - r**2
    return 2 * (3 * r**2 - 2) / (r * h**2), 2 * (14 * r**2 - 3 * r**4 - 9) / (r * h**3)


def controls():
    nodes, quad = leggauss(64)
    r = U + L * (1 + nodes) / 2
    quad = quad * L / 2
    h = 1 - r * r
    x = (r - U) / L
    p, j = target(r)
    out = {}

    def evaluate(case, p, j, m, d):
        raw = [float(quad @ (a * p + b * j)) for a, b in taps(r)]
        check = [float(quad @ (a * m + b * d)) for a, b, _, _ in weights(r)]
        assert np.max(np.abs(np.subtract(raw, check))) < 1e-11
        out[case] = [round(y, 11) + 0.0 for y in raw]

    evaluate("unit", p, j, 1, 1)
    evaluate("unchanged", 0 * p, 0 * j, 0, 0)
    evaluate("quartic_match", p, j - 3 * r / h**3, 0, 3 - 1 / h)

    # Synthetic profiles. Given m,D, choose N by the local release identity.
    def profile(name, m, mp, d, dp):
        z = d + (2 - 1 / h) * m
        dz = dp + (2 - 1 / h) * mp - 2 * r * m / h**2
        p = -2 * z / (r * h)
        pprime = -2 * dz / (r * h) - p * (1 / r - 2 * r / h)
        j = (6 + 7 * r * r) * p / (2 * h) - 1.5 * r * pprime + 3 * r * m / h**3
        evaluate(name, p, j, m, d)

    a, b, *_ = weights(r)[1]
    c = (quad @ b) / (quad @ (a * (x - 0.4)))
    assert c > 0
    profile("rest_only", 1 + c * (x - 0.4), c / L, 0, 0)
    profile(
        "moving_only",
        1 - (x - 0.4),
        -1 / L,
        1 - (x - 0.4) + 2 * C * r / L,
        (2 * C - 1) / L,
    )
    return dict(readings=out, rest_only_coefficient=round(float(c), 12))


def report():
    data = json.loads(source.OUT.read_bytes())
    predictions = []
    for row in data["predictions"]:
        t = row["energy_from_stress"] / 4
        assert abs(row["shells"][-1]["energy_from_clock"] - 4 * t) < 1e-11
        predictions.append(
            dict(
                width=row["width"],
                eta_times_both_means=t,
                eta_times_release=[t / r**2 for r in source.RIMS],
                eta_times_P_and_J=[[t * p for p in target(r)] for r in source.RIMS],
                eta_times_shell_volume=4 * np.pi * t * source.shell(U, V),
            )
        )
    return dict(
        scope="Conditional static effective geometry. Synthetic controls. No physical v4 echo inferred.",
        source_sha256=sha256(source.OUT.read_bytes()).hexdigest(),
        reference_radii=list(source.RIMS),
        predictions=predictions,
        control=controls(),
        error_coefficients_P_J=amplification(),
        measured_means=None,
        physical_eta=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
