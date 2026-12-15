"""A timelike comparison on two calibrated, supplied scalar reconstructions."""

import json
from pathlib import Path

import numpy as np

from ..row_28 import guide_current as guide, pair_chart as pair

OUT = Path(__file__).with_suffix(".json")
EARLY, LATE, WIDTH = 15 / 32, 17 / 32, 1 / 64
CLOCKS = (64, 128, 256)
HORIZON = int((LATE - EARLY + 2 * WIDTH) * max(CLOCKS))
TILT = 0.01
BOUND = 4.0
RESOLUTION = 0.001
CONTROLS = {
    "conformal": (0.0, 1 / 6),
    "matches_first_only": (2.0, 0.0),
    "opposite_shift": (-2.0, 1 / 3),
    "minimal": (0.0, 0.0),
    "added_mass": (0.5, 1 / 6),
}


def contact(data, m):
    # Both neutral and odd at 24, immediately before the third B visit.
    r = pair.r
    launch = m * pair.PILOTS[0] + (1 - m) * r.pure(r.S)
    return pair.prob(data["24"][5], launch)


def timelike_tail(delta, scale, x):
    """Normalized interior signal. scale is sectional curvature, x positive."""
    if scale <= 0:
        raise ValueError("need positive sectional curvature")
    q = abs(x) * max(1, abs(1 + delta / (2 * scale)))
    if not (0 <= x and q < 0.5):
        raise ValueError("outside the certified series region")
    term = ans = 1.0
    for n in range(60):
        term *= -x * (1 + delta / (scale * (n + 1) * (n + 2)))
        ans += term
    return delta * ans


def fixed_lag(data, base, w, n):
    first, last = (contact(data, m) for m in (EARLY, LATE))
    lag = int(n * (LATE - EARLY))
    factor = 2 * n**2 * first * last / base
    return dict(
        sweeps_per_unit=n,
        lag=lag,
        imaginary_contrast=float(2 * w[lag].imag),
        normalized=factor * float(2 * w[lag].imag),
        reversed=factor * float(2 * w[lag].conjugate().imag),
        tilted=factor * float(2 * (np.exp(1j * TILT) * w[lag]).imag),
        first_lag_h=float(2 * w[1].imag),
        max_abs_h_in_window=float(
            np.max(abs(2 * w[lag - n // 32 : lag + n // 32 + 1].imag))
        ),
    )


def panel(data, k, base, w):
    curvature = (k[0] ** 2 - k[1:] @ k[1:]) / base
    R = 12 * curvature
    early, late = (contact(data, m) for m in (EARLY, LATE))
    x = curvature * (LATE - EARLY) ** 2 * base / (4 * early * late)
    # Uniform on both timing gates. The denominator is bounded from below.
    a, b = (contact(data, m) for m in (EARLY - WIDTH, LATE - WIDTH))
    max_x = curvature * (LATE - EARLY + 2 * WIDTH) ** 2 * base / (4 * a * b)
    q = max_x * (1 + BOUND / (2 * curvature))
    if not (0 < q < 0.5):
        raise ArithmeticError("cannot resolve the tail throughout the gates")
    c = 1 - q / (1 - q)
    alternatives = {}
    for name, (m2, xi) in CONTROLS.items():
        delta = m2 + (xi - 1 / 6) * R
        if abs(delta) > BOUND:
            raise ValueError("control exceeds prior")
        alternatives[name] = dict(
            coefficient=m2,
            xi=xi,
            delta=delta,
            central_prediction=timelike_tail(delta, curvature, x),
            absolute_window_floor=c * abs(delta),
        )
    return dict(
        coefficients=k.tolist(),
        clicks=[early, late],
        sectional=curvature,
        scalar=R,
        x=x,
        upper_x=max_x,
        upper_ratio=q,
        minimum_relative_signal=c,
        conditional_error=RESOLUTION / c,
        signs=[fixed_lag(data, base, w, n) for n in CLOCKS],
        models=alternatives,
    )


def inversion(panels):
    (a, b) = panels
    x, y = a["scalar"], b["scalar"]
    if x <= 0 or y <= x:
        raise ValueError("need distinct ordered positive curvatures")
    s, t = a["conditional_error"], b["conditional_error"]
    return dict(
        abs_xi_shift=(s + t) / (y - x),
        abs_mass_coefficient=(y * s + x * t) / (y - x),
    )


def mixture(coeff, base, data):
    """Independent and common field draws have the same one-end rates."""
    k, last = coeff
    diff = last - k

    def inner(u, v):
        return 12 * (u[0] * v[0] - u[1:] @ v[1:]) / base

    b, c = 2 * inner(k, diff), inner(diff, diff)
    end = inner(last, last)
    mid = 12 + b / 2 + c / 4
    # A smooth term invisible at both ends of the scan.
    delta = (mid - 12) * (mid - end) / 4
    x = (
        (mid / 12)
        * (LATE - EARLY) ** 2
        * base
        / (4 * EARLY * LATE * ((k[0] + last[0]) / 2) ** 2)
    )
    # A timelike rectangle, with only Y varied. Raw two-click experiment.
    r = pair.r

    def rates(m):
        rows = []
        for s in (1, -1):
            rho = r.Q @ ((m * np.eye(2) + s * 3 / 16 * r.Y) / 2) @ r.Q.T + (
                1 - m
            ) * r.pure(r.S)
            rows.append([pair.prob(d["24"][5], rho) for d in data])
        return np.array(rows)

    early, late = rates(0.25), rates(0.75)

    def record(joint):
        return dict(
            joint=joint.tolist(),
            determinant=float(np.linalg.det(joint)),
            cross_ratio=joint[0, 0] * joint[1, 1] / (joint[0, 1] * joint[1, 0]),
        )

    common = early @ late.T / 2
    separate = np.outer(early.mean(axis=1), late.mean(axis=1))
    return dict(
        scalar_polynomial=[12.0, b, c],
        mid_scalar=mid,
        mid_quadratic_shift=delta,
        quadratic_mid_tail=timelike_tail(delta, mid / 12, x),
        early_rates=early.tolist(),
        late_rates=late.tolist(),
        common=record(common),
        independent=record(separate),
    )


def report():
    r = pair.r
    digest = pair.sha256(pair.MANIFEST.read_bytes()).hexdigest()
    if digest != r.v.o.ci.g.PIN or tuple(r.v.FIELDS) != (0, -1):
        raise ValueError("unexpected pilot identity")
    key, homes = r.v.find(r.md.GROUP)
    data = [pair.taps(key, f, 5) for f in r.v.FIELDS]
    coeff = [pair.calibrate(d["24"][5]) for d in data]
    base = coeff[0][0] ** 2 - coeff[0][1:] @ coeff[0][1:]
    tapes = guide.tapes(HORIZON)
    ordered = guide.ordered(tapes)
    size, pad = guide.geometry(HORIZON)
    panels = [panel(d, k, base, ordered) for d, k in zip(data, coeff, strict=True)]
    return dict(
        scope="Prepared guide signs and independent 24 triggers, supplied metric and delay identification",
        group=r.md.GROUP,
        homes=homes.tolist(),
        manifest_sha256=digest,
        fields=list(r.v.FIELDS),
        reference_determinant=base,
        guide_holders_per_path=size,
        readers=list(range(pad, pad + 4)),
        gate_centres=[EARLY, LATE],
        half_width=WIDTH,
        phase_control=TILT,
        normalized_error_assumed=RESOLUTION,
        absolute_delta_assumed=BOUND,
        panels=panels,
        mixture=mixture(coeff, base, data),
        conditional_bounds=inversion(panels),
        common_physical_curvatures=None,
        gravitational_strength=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
