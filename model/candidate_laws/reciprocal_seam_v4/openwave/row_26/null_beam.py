"""Recover a signed scalar source from the two ends of a prepared diamond."""

import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import harmonic_stress as h, tilted_cap as cap

OUT = Path(__file__).with_suffix(".json")
GUIDE = h.t.guide
RESOLUTIONS = (512, 1024, 2048)
SPEEDS = (0.0, 0.6, -0.6)
RADIUS = 1 / 8
HORIZON = 768
SIGN = np.array([1.0, 1.0, -1.0])


def stencil(gain, axis):
    """Degree-two evaluation functional on the 30 calibrated directions."""
    nu, weights = h.sky()
    direction = (axis - gain[1:]) / gain[0]
    if abs(np.linalg.norm(direction) - 1) > 1e-12:
        raise ValueError("need null direction")
    z = nu @ direction
    return nu, weights * (1 + 3 * z + 2.5 * (3 * z * z - 1))


def displacement(gain, axis, contact, n, point, correct=True):
    nu, weights = stencil(gain, axis)
    schedule = (point[0] - nu @ point[1:]) * n
    mid = np.rint(schedule)
    d = schedule - mid
    mix = np.stack([d * (d - 1) / 2, 1 - d * d, d * (d + 1) / 2], axis=1)
    ticks = mid[:, None] + np.arange(-1, 2)
    offsets = np.arange(-4, 5)
    taps = -np.sign(offsets) * contact[abs(offsets)] * n / 2
    time = (ticks[:, :, None] + offsets) / n
    if time.min() < 0.25 or time.max() > 0.75:
        raise ValueError("pulse has left the calibrated region")
    z = time - 0.5
    a = gain[0]
    first = a * z * z / 2
    sq = a * a * (z**3 / 3 - (z / (3 * n * n) if correct else 0))
    profiles = np.stack([first, (z - sq) / 2, (z + sq) / 2])
    return np.einsum("p,pi,lpiu,u->l", weights, mix, profiles, taps)


def vacuum(tape, n, delta):
    """Adjacent time weights and midpoint bands with integer-stop interpolation."""
    bins = n // 4
    nodes = (2 * np.arange(bins) + 1) / bins - 1
    lag = n * (delta[0] - np.linalg.norm(delta[1:]) * nodes)
    lo = np.floor(lag).astype(int)
    if lo.min() < 3 or lo.max() + 2 >= len(tape):
        raise ValueError("need positive separated lags clear of both ends")
    mix = lag - lo
    value = (1 - mix) * GUIDE.smooth(tape, lo) + mix * GUIDE.smooth(tape, lo + 1)
    return float(n * n * np.mean(value.real) / (4 * pi)), [
        int(lo.min() - 1),
        int(lo.max() + 2),
    ]


def read_mode(p0, pa, pb):
    """One no-click question at finite amplitude. No thermal occupation input."""
    if not (0 < pa <= p0 <= 1 and 0 < pb <= p0):
        raise ValueError("incompatible no-click rates")
    q = 2 * pa / p0 - (pb / p0) ** 2
    if not 0 < q <= 1:
        raise ValueError("not a common displaced thermal mode")
    return -log(q) / p0


def detector(radius, lam2, centre, strength=4096.0):
    # Independent direction along the spatial component of the null profile.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    x = 0.625 + 0.375 * nodes
    w = weights * 0.375 * 4 * pi**2 * x / np.sinh(pi * x) ** 2
    mass = w.sum()
    thermal = float(w @ (1 / np.expm1(2 * pi * x)) / mass)
    p0 = 1 / (1 + thermal)
    f = w * np.sqrt(1 + x**2)
    calibration = f.sum() ** 2 / (3 * mass)
    linear = calibration * radius**4 * lam2
    quadratic = linear * (centre**2 + lam2 * radius**2 * ((x @ f) / f.sum()) ** 2 / 4)
    # Exact no-click marginal of a displaced thermal oscillator.
    pa = (
        p0
        * (exp(-2 * strength * p0 * linear) + exp(-2 * strength * p0 * quadratic))
        / 2
    )
    pb = p0 * exp(-strength * p0 * quadratic)
    signed = read_mode(p0, pa, pb)
    return dict(
        strength=strength,
        band=[0.25, 1.0],
        normalization=calibration,
        centre_value=centre,
        linear_power=linear,
        quadratic_power=quadratic,
        no_click=[p0, pa, pb],
        contrast=signed,
        entropy_prediction=signed * (8 * pi**2 / 15) / (2 * strength * calibration),
    )


def off_axis(r, lam2, d, e=100.0):
    """A transverse null-wave modulation invisible on the entire central line."""
    y = r / 4
    slope = sqrt(lam2)
    gains = [
        (1 + sign * e * y * d) * (1 + sign * e * y * (d + slope * r / 2))
        for sign in [1, -1]
    ]
    return dict(
        coefficient=e,
        central_K_ratio=1.0,
        true_entropy_ratio=1 + e * e * (d * d * r**2 / 7 + lam2 * r**4 / 63),
        side_K_ratios=gains,
        required_side_difference=2 * e * y * (2 * d + slope * r / 2),
    )


def side_readings(data, gain, axis, points, r, w):
    direction = np.array(data["flat_frame"])[2]
    n = max(RESOLUTIONS)
    first = points.mean(axis=0)
    last = first + (points[1] - points[0]) / 4
    out = []
    for s in (0, 1, -1):
        early, late = [
            displacement(gain, axis, 2 * w.imag, n, p + s * r * direction / 4)
            for p in (first, last)
        ]
        out.append(float((early * SIGN) @ late))
    return out


def experiment(data, gain, v, w):
    patch = cap.cap(data, RADIUS, v)
    if not patch["in_plateau"]:
        raise ValueError("outside preparation")
    points = patch["original_tips"][0]
    axis = np.array(data["flat_frame"])[1, 1:]
    flat = patch["flat_speed"]
    radius = patch["flat_radius"]
    # Conformal stress flux of the smooth displacement contrast in the flat ball.
    lam2 = (1 - flat) / (1 + flat)
    target = 8 * pi**2 * radius**4 * lam2 / 15
    product = float(np.prod(points @ gain))
    average = points.mean(axis=0) - np.asarray(data["point"])
    centre = gain @ average - axis @ average[1:]
    trials = []
    for n in RESOLUTIONS:
        profile = np.stack([displacement(gain, axis, 2 * w.imag, n, p) for p in points])
        diff = (profile * SIGN) @ profile.T
        base, lags = vacuum(w, n, points[1] - points[0])
        slope = diff[0, 1] / (60 * base)
        trials.append(
            dict(
                sweeps_per_delay=n,
                polar_bands=n // 4,
                used_lags=lags,
                profiles=profile.tolist(),
                contrast=diff.tolist(),
                ordered_vacuum=product * base,
                perturbation=product * diff[0, 1],
                predicted_entropy=slope,
                relative_error=slope / target - 1,
            )
        )
    return dict(
        speed=v,
        flat_speed=flat,
        flat_radius=radius,
        tips=points.tolist(),
        gain_product=product,
        conditional_entropy=target,
        one_mode=detector(radius, lam2, centre),
        control=off_axis(radius, lam2, centre),
        side_readings=side_readings(data, gain, axis, points, radius, w),
        stationarity_required_eta_area=-target,
        profiles=trials,
    )


def report():
    data = json.loads(h.OUT.read_bytes())
    digest = h.sha256(h.t.pair.MANIFEST.read_bytes()).hexdigest()
    if digest != data["manifest_sha256"] or digest != h.t.pair.r.v.o.ci.g.PIN:
        raise ValueError("unexpected identity")
    gain = np.array(data["gain_coefficients"])
    size, start = GUIDE.geometry(HORIZON)
    w = GUIDE.ordered(GUIDE.tapes(HORIZON))
    arms = [experiment(data, gain, v, w) for v in SPEEDS]
    return dict(
        scope="Prepared scalar contrast, conditional regional entropy and required fixed-volume area response",
        group=data["group"],
        manifest_sha256=digest,
        calibration=h.OUT.name,
        holders_per_path=size,
        readers=list(range(start, start + 4)),
        radius=RADIUS,
        arms=arms,
        one_mode_ratio=arms[2]["one_mode"]["contrast"]
        / arms[1]["one_mode"]["contrast"],
        predicted_ratio=arms[2]["conditional_entropy"] / arms[1]["conditional_entropy"],
        measured_area=None,
        measured_regional_entropy=None,
        gravitational_strength=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
