"""Recover the electric spectrum using local records and test a round-sphere identification."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import math

import sympy as sp

from ....electric import ElectricField
from ..central_capacity import measure as capacity

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "readings.json"
CENTRES = (4, 12, 24)
SAMPLES = 42
ERROR = sp.Rational(1, 10**8)


def differences(trace):
    """Use the centred negative second difference in local appointment units."""
    levels = [dict(enumerate(trace))]
    for order in range(1, 4):
        previous = levels[-1]
        levels.append(
            {
                i: 2 * previous[i] - previous[i - 1] - previous[i + 1]
                for i in range(order, len(trace) - order)
            }
        )
    return levels


def row(levels, i):
    return [levels[2][i], -levels[1][i], levels[0][i]]


def identify(trace):
    """Third-order polynomial of the second difference, inferred from one local record."""
    levels = differences(trace)
    matrix = sp.Matrix([row(levels, i) for i in CENTRES])
    inverse = matrix.inv()
    fit = inverse * sp.Matrix([levels[3][i] for i in CENTRES])
    a, b, c = fit
    # Each k-fold second difference has absolute coefficient sum 4^k.
    norm = max(sum(abs(value) for value in inverse.row(i)) for i in range(3))
    perturb = (16 + 4 + 1) * ERROR
    assert norm * perturb < 1
    residual = ERROR * (64 + 16 * abs(a) + 4 * abs(b) + abs(c))
    tol = norm * residual / (1 - norm * perturb)
    assert min(a, b, c) > tol
    ratio = [(b - tol) / (a + tol) ** 2, (b + tol) / (a - tol) ** 2]
    return tuple(fit), tol, ratio


def residuals(trace, fit):
    levels = differences(trace)
    return [
        sum(x * y for x, y in zip(row(levels, i), fit)) - levels[3][i]
        for i in sorted(levels[3])
    ]


def record(field, length=SAMPLES):
    return [
        [sp.Rational(x) for x in local] for local in capacity.local_trace(field, length)
    ]


def run():
    raw = capacity.RAW.read_bytes()
    sample = json.loads(raw)
    graph, seams, rings, rim, incidence, gram, _ = capacity.survey(sample)
    stocks, reference = capacity.calibration(graph, seams, rings, rim, incidence, gram)

    def launch(word):
        return capacity.write(graph, seams, rings, reference, stocks, word)

    initial = record(launch((1, 0)))
    fit, tol, bounds = identify(initial[0])
    assert fit == (2, sp.Rational(106, 81), sp.Rational(204, 729))
    # Predict the response to a distinct writer and a sign reversal at BOTH taps.
    held = record(launch((0, -1)))
    assert all(any(t) and not any(residuals(t, fit)) for t in [initial[1], *held])
    # A physically parked face changes the continuation on the same written flux.
    original = launch((1, 0))
    reduced = ElectricField(
        seams, {e: original.read(*e) for e in seams}, faces=rings[:2]
    )
    altered = record(reduced)
    mismatch = max(abs(r) for t in altered for r in residuals(t, fit))
    assert mismatch > 100 * ERROR
    silent = record(launch((0, 0)))
    assert not any(x for t in silent for x in t)

    # An independent positive control is the exact finite-step response of a
    # scalar sphere's first three multipoles with one unknown common scale.
    sphere = [Fraction(i, 12) for i in (2, 6, 12)]
    traces = [[Fraction(0), Fraction(1)] for _ in sphere]
    for lam, t in zip(sphere, traces):
        for _ in range(SAMPLES - 2):
            t.append((2 - lam) * t[-1] - t[-2])
    synthetic = [sp.Rational(sum(v)) for v in zip(*traces)]
    sf, _, sb = identify(synthetic)
    sphere_ratio = sp.Rational(27, 100)
    assert sf[1] / sf[0] ** 2 == sphere_ratio and sb[0] < sphere_ratio < sb[1]
    assert bounds[0] > sphere_ratio

    # Independent structural check of the source for the three observable modes.
    x = sp.symbols("x")
    poly = x**3 - fit[0] * x**2 + fit[1] * x - fit[2]
    assert sp.expand(poly - (gram / 9).charpoly(x).as_expr()) == 0
    assert sp.factor(poly) == sp.factor(
        (x - sp.Rational(2, 3)) * ((x - sp.Rational(2, 3)) ** 2 - sp.Rational(2, 81))
    )
    return dict(
        release=sample["release"]
        if "release" in sample
        else "20261203-electric-seams-v1",
        material_sha256=sha256(raw).hexdigest(),
        manifests_sha256=json.loads(capacity.OUT.read_text())["manifests_sha256"],
        receiver_taps=capacity.TAPS,
        centres=CENTRES,
        readings_per_tap=SAMPLES,
        generator_unit="one booked free electric comparison; no proper-time conversion",
        data=dict(
            central_calibration=list(map(str, initial[0])),
            second_reader=list(map(str, initial[1])),
            held_other_writer=[list(map(str, t)) for t in held],
        ),
        cubic_coefficients=list(map(str, fit)),
        certified_input_error=str(ERROR),
        coefficient_error_upper=math.ceil(float(tol) * 1e9) / 1e9,
        scale_free_ratio=str(fit[1] / fit[0] ** 2),
        ratio_interval=[
            math.floor(float(bounds[0]) * 1e8) / 1e8,
            math.ceil(float(bounds[1]) * 1e8) / 1e8,
        ],
        sphere_low_multipoles_ratio=str(sphere_ratio),
        held_predictions=3 * (SAMPLES - 6),
        face_withdrawal_max_residual=float(mismatch),
        blank_max_residual=0,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    if args.archive:
        assert json.loads(
            json.dumps(capacity.marked.clock.m.aperture(args.archive))
        ) == json.loads(capacity.RAW.read_bytes())
    result = json.loads(json.dumps(run()))
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(OUTPUT.read_text()):
        raise SystemExit("Published spectrum changed")
    print(
        "Verified the spectrum at two local receivers, held traces and the sphere comparison."
    )
