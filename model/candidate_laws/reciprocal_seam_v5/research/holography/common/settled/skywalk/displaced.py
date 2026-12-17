"""Hold the displaced-ball prediction out of the angular Green reconstruction."""

import argparse
import json
from hashlib import sha256
from math import cos, pi, prod, sin, sqrt

import numpy as np

from . import kernel as k

PIN = "decf877486a45e1c124d59c0e476e4013478a64448cb04711c9afce2b6da7fec"
POLE = pi / 4
N0 = 1 / sqrt(2)
SCALE = 2 / (pi * N0)
ORDERS = (2, 4, 8, 16, 32, 64, 128, 256, 1024, 4096, 16384, 65536)
CASES = {
    "plus": (POLE, pi / 8),
    "minus": (-POLE, pi / 8),
    "plus_wide": (POLE, pi / 6),
    "minus_wide": (-POLE, pi / 6),
    "both": (0, pi / 3),
    "offset_inside": (pi / 6, pi / 8),
    "offset_outside": (pi / 12, pi / 8),
}


def registration():
    raw = (k.HERE / "receipt.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    source = json.loads(raw)
    info, _, _, u = k.record()
    assert k.stable(info) == source["registration"]
    k.close(u[1], -u[2])
    k.close(k.clock(u[1:]), [N0, N0])
    k.close(u[1], [0.5, 0.5, 0])
    sources = np.column_stack((k.clock(u[1:]), u[1:]))
    k.close(sources @ sources.T, np.eye(2))
    for r in source["moments"]:
        assert r["point_source_green"] == k.stable(k.green(r["order"]))
    return {
        "job": source["job"],
        "manifest": info["manifest"],
        "extract": info["extract"],
        "skywalk_sha256": PIN,
        "signed_launches": sources.tolist(),
        "signed_mass": [0.5, -0.5],
    }


def spectrum(m):
    """Return the nonzero bands of the antipodally even, equator-odd field."""
    assert m >= 2 and m % 2 == 0
    j = np.arange(1, m, dtype=float)
    n = (j + 2)[::2]
    log_inverse = np.cumsum(np.log1p((3 + 2 * j) / (m - j)))[::2]
    g = np.exp(-log_inverse) / (-m * np.expm1(-log_inverse))
    factor = (n * n - 4) * g
    assert (np.diff(np.r_[1.0, factor, 0.0]) <= 1e-13).all()
    return n, g


def zonal(n, d):
    return n if d == 0 else np.sin(n * d) / sin(d)


def integrate(n, g, t, R):
    """Boundary and interior averages integrated over the exact hypersphere."""
    d, e = abs(t - POLE), abs(t + POLE)
    modes = SCALE * g * (zonal(n, d) - zonal(n, e))
    area = sin(R) * np.sum(modes * np.sin(n * R))
    radial = 0.5 * (np.sin((n - 1) * R) / (n - 1) - np.sin((n + 1) * R) / (n + 1))
    volume = np.sum(modes * radial)
    return np.array([area, volume])


def pointwise(n, g, x):
    """Chebyshev recurrence at raw dot products. No angle averages."""
    p = np.ones_like(x)
    q = 2 * x
    h = np.zeros_like(x)
    for z, gain in zip(n, g, strict=True):
        p, q = 2 * x * q - p, (4 * x * x - 1) * q - 2 * x * p
        h += gain * z * p
    return SCALE * h


def quadrature(n, g, t, R):
    """Separate 3D integration, averaging azimuth by its exact symmetry."""
    assert n[-1] <= 129
    z, w = np.polynomial.legendre.leggauss(len(n) + 2)
    s, v = np.polynomial.legendre.leggauss(int(n[-1]) + 18)
    s = np.r_[R, (s + 1) * R / 2][:, None]

    def field(d):
        dot = np.cos(s) * cos(d) + np.sin(s) * z[None, :] * sin(d)
        return pointwise(n, g, dot)

    values = (field(POLE - t) - field(-POLE - t)) @ w / 2
    weighted = values * np.sin(s[:, 0]) ** 2
    return np.array([weighted[0], R / 2 * np.sum(weighted[1:] * v)])


def formula(d, R):
    """Independent continuum integration of the two-pole fundamental solution."""

    def f(t):
        return cos(2 * t) / sin(t)

    def primitive(t):
        return cos(t) - 2 * cos(t) ** 3 / 3

    assert R + d < pi
    area = sin(R) ** 2 * cos(min(d, R)) * f(max(d, R))
    volume = 0 if d == 0 else f(d) * sin(min(d, R)) ** 3 / 3
    if d < R:
        volume += cos(d) * (primitive(R) - primitive(d))
    return np.array([area, volume])


def limiting_terms(t, R):
    return (formula(abs(POLE - t), R) - formula(abs(POLE + t), R)) / (2 * N0)


def bounds(n, g, t, R):
    """Abel summation bounds for integrated trace and volume, no trace norm assumption."""
    if t == 0:
        return np.zeros(2)
    a = (n * n - 4) * g
    drops = np.maximum(0.0, -np.diff(np.r_[1.0, a, 0.0]))
    j = np.r_[n, n[-1] + 2]
    tail = 0.25 * (1 / (j - 2) + 1 / j)
    trace = np.zeros_like(j)
    vol = np.zeros_like(j)
    for d in (abs(POLE - t), abs(POLE + t)):
        if d == 0:
            trace += j / (j * j - 4)
            vol += j * j * tail / (j * j - 1)
        else:
            trace += sin(R) * tail / sin(d)
            vol += j * tail / (sin(d) * (j * j - 1))
    return SCALE * np.array([np.sum(drops * trace), np.sum(drops * vol)])


def budget(terms, R):
    area, volume = terms
    correction = 3 * cos(R) / sin(R) * volume
    return {
        "rim": area,
        "bulk": volume,
        "volume_adjustment": correction,
        "fixed_volume_contraction": correction - area,
    }


def target(t, R):
    def w(d):
        return max(0, cos(d) - cos(R)) / sin(R)

    return (w(POLE - t) - w(POLE + t)) / (2 * N0)


def scale(s):
    return sin(2 * s) * (1 - cos(2 * s))


def cap_scores(m, t, R):
    """Recover the integrated trace at a withheld aperture using strictly interior counts."""
    count = m // 2
    x = cos(2 * R)
    half = 0.6 * min(1 - x, x - cos(pi - 2 * abs(t)))
    centre = x + half / 5
    t0 = (x - centre) / half
    theta = pi * (np.arange(count) + 0.5) / count
    caps = 0.5 * np.arccos(centre + half * np.cos(theta))
    assert (abs(caps - R) > 1e-8).all() and np.max(caps) + abs(t) < pi / 2
    order = np.arange(1, count)
    angle = np.arccos(t0)
    transform = 2 / count * np.cos(np.outer(order, theta))
    value = 1 / count + np.cos(order * angle) @ transform
    slope = (order * np.sin(order * angle)) @ transform / (half * sin(angle))
    p = np.array([scale(s) for s in caps])
    v = scale(R) * value / p
    b = (
        scale(R)
        * ((3 * cos(R) / sin(R) - sin(R) / cos(R)) * value - 2 * sin(2 * R) * slope)
        / p
    )
    return caps, np.stack([b, v])


def finite_counts(m, t, R):
    """Independent finite-horizon expectation. Sum actual transition powers before quadrature."""
    n = np.arange(3, m + 2, 2)
    rho = np.array(
        [prod((m - j) / (m + 3 + j) for j in range(1, int(r) - 1)) for r in n]
    )
    g = np.zeros(len(n))
    power = np.ones(len(n))
    rounds = 256
    for _ in range(rounds):
        power *= rho
        g += power / m
    caps, weights = cap_scores(m, t, R)
    volume = np.array([quadrature(n, g, t, s)[1] for s in caps])
    inferred = weights @ volume
    net = 3 * cos(R) / sin(R) * weights[1] - weights[0]
    l1 = np.sum(abs(net))
    tail = 2 * SCALE * np.sum(n**2 * power * rho / (m * (1 - rho)))
    radius = np.max(caps)
    return inferred, {
        "caps": len(caps),
        "min_rim_separation": np.min(abs(caps - R)),
        "rounds": rounds,
        "integrated_trace": inferred[0],
        "interior": inferred[1],
        "contraction": net @ volume,
        "count_error_multiplier": l1,
        "remaining_tail_below_1e_10": bool(
            l1 * tail * (radius / 2 - sin(2 * radius) / 4) < 1e-10
        ),
    }


def continuation(m, t, R, x):
    """Continue the first admitted report with the even-mode resolvent."""
    n, g = spectrum(m)
    axial = sin(t) * (x[:, 1] + x[:, 2]) / sqrt(2)
    clock = cos(t) * x[:, 0]
    arguments = np.stack((axial + clock, axial - clock))
    p = np.ones_like(arguments)
    q = 2 * arguments
    score = np.zeros((2, len(x)))
    for freq, gain in zip(n, g + 1 / m, strict=True):
        p, q = 2 * arguments * q - p, (4 * arguments**2 - 1) * q - 2 * arguments * p
        factor = (
            2
            / pi
            * gain
            * np.divide(p[0] - p[1], x[:, 0], out=np.zeros(len(x)), where=x[:, 0] > 0)
        )
        score[0] += factor * sin(R) * sin(freq * R)
        score[1] += (
            factor
            * 0.5
            * (sin((freq - 1) * R) / (freq - 1) - sin((freq + 1) * R) / (freq + 1))
        )
    return score


def estimate(values, success):
    # Same proposed word for the two arms. Keep the covariance.
    a, b = success[:, 1], success[:, 2]
    pa = values[a].mean()
    pb = values[b].mean()
    influence = 0.5 * (a * (values - pa) / a.mean() - b * (values - pb) / b.mean())
    return 0.5 * (pa - pb), influence.std(ddof=1) / sqrt(len(values))


def contrast(m, x, success, flips):
    out = {}
    for name in ("plus", "plus_wide", "offset_inside", "offset_outside"):
        t, R = CASES[name]
        values = continuation(m, t, R, x)
        estimates = [estimate(row, success)[0] for row in values]
        net = 3 * cos(R) / sin(R) * values[1] - values[0]
        r, err = estimate(net, success)
        f, s = estimate(net * flips, success)
        result = budget(estimates, R)
        k.close(result["fixed_volume_contraction"], r)
        out[name] = {**result, "paired_se": err, "random_Z_control": f, "control_se": s}
    return out


def one_hop():
    """Replay the 64-turn proposals. Only the sign-flip control takes new tickets."""
    rng = np.random.default_rng(k.SEED)
    v = k.candidates(rng, k.WORDS)
    u, n = k.measured(rng, v)
    anchors = np.array([k.radii.VECTORS[i] for i in k.NAMES])
    angles = u @ anchors.T
    product = np.outer(n, k.clock(anchors))
    x = np.column_stack((n, u))
    x /= np.linalg.norm(x, axis=1)[:, None]
    readings = {}
    control_rng = np.random.default_rng(k.SEED + 39)
    for pin in json.loads((k.HERE / "receipt.json").read_text())["moments"]:
        m = pin["order"]
        mark = 2 * rng.random(product.shape) ** (1 / m)
        taken = (mark <= 1 + angles + product) & (mark > 1 + angles - product)
        assert taken.sum(axis=0).tolist() == pin["successes"]
        k.close(
            ((taken.T @ k.features(u)) / taken.sum(axis=0)[:, None])[:, [1, 4]],
            pin["admitted_x_xy"],
            1e-10,
        )
        readings[str(m)] = contrast(
            m, x, taken, 2 * control_rng.integers(2, size=len(x)) - 1
        )
        if m == 2:
            success = taken
    aperture = pi / 5
    centres = sorted({t for t, _ in CASES.values()})
    delta = 0.01
    result = {}
    for t in centres:
        axis = np.array([cos(t), sin(t) / sqrt(2), sin(t) / sqrt(2), 0])
        inside = x @ axis > cos(aperture)
        assert (x[inside, 0] > cos(abs(t) + aperture)).all()
        score = np.zeros(len(x))
        score[inside] = 1 / x[inside, 0]
        tally = []
        err = 0.0
        for j in (1, 2):
            y = score[success[:, j]]
            tally.append(
                {"admitted": len(y), "inside": int((y > 0).sum()), "mean": y.mean()}
            )
            err += (
                0.3
                * sqrt(np.log(4 * len(centres) / delta) / (2 * len(y)))
                / cos(abs(t) + aperture)
            )
        volume = 0.3 * (tally[0]["mean"] - tally[1]["mean"])
        result[t] = {
            "counts": tally,
            "interior_estimate": volume,
            "radius_99_family": err,
        }
    output = {}
    for name, (t, R) in CASES.items():
        factor = scale(R) * sin(R) / (cos(R) * scale(aperture))
        output[name] = {
            **result[t],
            "transfer": factor,
            "contraction": result[t]["interior_estimate"] * factor,
            "contraction_radius_99_family": result[t]["radius_99_family"] * factor,
        }
    return {
        "cap_count_order": 2,
        "read_aperture": aperture,
        "panels": output,
        "first_report_continuation": readings,
        "flip_seed": k.SEED + 39,
    }


def run():
    info = registration()
    panels = {
        name: {"centre_angle": t, "aperture": R, "orders": {}}
        for name, (t, R) in CASES.items()
    }
    # Freeze each integral before evaluating the small-ball prediction.
    worst = 0.0
    replayed = one_hop()
    for m in ORDERS:
        n, g = spectrum(m)
        for name, (t, R) in CASES.items():
            assert abs(t) + R < pi / 2
            terms = integrate(n, g, t, R)
            if m <= 128:
                via_points = quadrature(n, g, t, R)
                worst = max(worst, float(np.max(abs(terms - via_points))))
                k.close(terms, via_points)
            held = {}
            if m <= 32:
                observation, held = finite_counts(m, t, R)
                k.close(terms, observation, atol=1e-10)
                assert held["remaining_tail_below_1e_10"]
            limits = bounds(n, g, t, R)
            panels[name]["orders"][str(m)] = {
                **budget(terms, R),
                **({"withheld_cap_counts": held} if held else {}),
                "trace_bound": limits[0],
                "bulk_bound": limits[1],
                "contraction_bound": limits[0] + 3 * cos(R) / sin(R) * limits[1],
            }
    for name, (t, R) in CASES.items():
        limit = limiting_terms(t, R)
        ref = budget(limit, R)
        predicted = target(t, R)
        k.close(ref["fixed_volume_contraction"], predicted)
        for item in panels[name]["orders"].values():
            assert abs(item["rim"] - ref["rim"]) <= item["trace_bound"] + 1e-12
            assert abs(item["bulk"] - ref["bulk"]) <= item["bulk_bound"] + 1e-12
            assert (
                abs(item["fixed_volume_contraction"] - predicted)
                <= item["contraction_bound"] + 1e-12
            )
        panels[name].update(
            {
                "continuum": ref,
                "held_target": predicted,
                "linear_at_one_sixteenth": predicted / 16,
            }
        )
    return {
        "registration": info,
        "basis": "even degrees, odd across the equator",
        "pointwise_quadrature_within_2e_11": bool(worst < 2e-11),
        "one_hop": replayed,
        "panels": panels,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = k.stable(run())
    path = k.HERE / "displaced.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_text()) == data
    print(
        f"Replayed {len(CASES)} balls at {len(ORDERS)} orders, independently checked trace and volume."
    )
