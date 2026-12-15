"""Does a local [m,2m] entropy rate respond correctly to a compact wave?"""

import json
from math import e, exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import expn

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
STAR = pulse.M0
INNER = 2 / 3
OUTER = 4 / 5
LIGHT = 9 / 16
EPOCH = 15 / 64


def gap(m, z, b):
    """Signed distance from the aperture's middle section to the support."""
    if not 0 <= z < m < 0.5:
        raise ValueError("aperture outside calibrated chart")
    return z - m / 2 - abs(1.5 * m - STAR) - b


def partial(m, z, b):
    """For a cap slicing right through the outgoing shell, integrate both versions."""
    r0 = m / 2
    d = 1.5 * m - STAR
    if d <= b or abs(r0 - z) >= d - b or r0 + z <= d + b or z <= 0:
        raise ValueError("need a partial angular cut on the entire shell")

    def integrands(r):
        t = d - r
        v = 1 - (t / b) ** 2
        h = t * exp(1 - 1 / v) / b**2
        w = e * v * expn(2, 1 / v) / (4 * r)
        wt = -h / (2 * r)
        wr = (h / 2 - w) / r
        wtt = -exp(1 - 1 / v) * (1 - 2 * (1 - v) / v**2) / (2 * r * b**2)
        kinetic = (wt * wt + wr * wr) / 2
        improved = wt * wt / 2 + wr * wr / 6 - w * wtt / 3
        c = (r * r + z * z - r0 * r0) / (2 * r * z)
        fraction = (1 - c) / 2
        weight = r * z * (1 - c) ** 2 / 2
        scale = 4 * pi**2 * r * r / r0
        return (
            scale * (kinetic * weight + w * w * fraction),
            scale * improved * weight,
            2 * pi**2 * r0 * r * w * w / (3 * z),
        )

    return [
        quad(lambda r: integrands(r)[i], d - b, d + b, epsabs=1e-13)[0]
        for i in range(3)
    ]


def annulus(b):
    """A common static slice, both regional apertures and the blind rim clocks."""
    points = []
    for a in (INNER, OUTER):
        q = sqrt(1 - a * a)
        m = EPOCH / q
        r = a * m
        margin = gap(m, r, b)
        assert margin > 0 and abs(m - STAR) + b < r and m + r < 1
        y = pulse.clock(r, b, m - STAR)
        points.append(dict(a=a, q=q, margin=margin, regional=y, area_test=a * y / q))
    left, right = points
    # Integrate the spatial goal only over the annulus. The interior cancels.
    energy = (right["area_test"] - left["area_test"]) / (
        2 * pi * (1 / right["q"] - 1 / left["q"])
    )
    assert abs(energy - STAR * pulse.energy(b)[0]) < 1e-10
    return dict(
        epoch=EPOCH,
        endpoints=points,
        inferred_energy=energy,
        required_eta_mean_mu=energy / 4,
        dial_mean_mu=0,
    )


def example(b):
    mass, second = pulse.energy(b)
    m = 1 / 3
    coefficient = 2 * pi * mass

    def measured(x):
        # Integrated slopes from the translated clock interval and spatial moment.
        y = m + x
        radius = y / 2
        delay = 1.5 * y - STAR
        assert abs(x) + b + abs(delay) < radius and gap(y, abs(x), b) < 0
        return y * (pulse.clock(radius, b, delay) - pi * mass * x**2 / radius)

    steps = [1 / 32, 1 / 64]
    curvature = [
        2 * m * (measured(step) + measured(-step) - 2 * measured(0)) / step**2
        for step in steps
    ]
    assert np.allclose(curvature, -4 * coefficient, rtol=1e-10, atol=0)
    assert abs(measured(0) - coefficient * (1 / 36 - second / mass)) < 1e-12
    whole, bulk, rim = partial(9 / 20, 9 / 80, b)
    assert rim > 0 and abs(whole - bulk - rim) < 1e-10
    assert 9 / 80 > abs(9 / 20 - STAR) + b
    # Radial outward ray, r+m constant. The two inequalities hold on the full tube.
    clearance = min(LIGHT - STAR - b, STAR - b - LIGHT * (2 - INNER) / (1 + INNER))
    assert clearance > 0
    for a in np.linspace(INNER, OUTER, 81):
        y = LIGHT / (1 + a)
        assert gap(y, a * y, b) >= clearance - 1e-14
    energy = pulse.caps(b)["static_energy"]
    mu = pi * energy / 8  # C times the conditional mass length
    redshift = mu * (1 / (INNER * (1 - INNER**2)) - 1 / (OUTER * (1 - OUTER**2)))
    assert abs(redshift + 139 * mu / 180) < 1e-12
    return dict(
        width=b,
        mass=mass,
        enclosed=dict(
            aperture=measured(0) / m,
            steps=steps,
            C_null_response=curvature,
            source_null=0,
        ),
        partial=dict(whole=whole, improved=bulk, rim=rim),
        annulus=annulus(b),
        exterior=dict(
            clearance=clearance,
            clock_change=0,
            release_change=0,
            conditional_C_mu=mu,
            conditional_C_log_ratio_change=redshift,
            conditional_C_release_changes=[-mu / x**2 for x in (INNER, OUTER)],
        ),
    )


def report():
    return dict(
        scope="Ideal compact scalar comparison, C fixed. Exterior predictions require the separate gravity premises.",
        centre=STAR,
        inner=INNER,
        outer=OUTER,
        outward_m_plus_radius=LIGHT,
        comparisons=[example(b) for b in pulse.WIDTHS],
    )


def test_dial():
    data = report()
    u, v = data["comparisons"]
    assert abs(v["mass"] / u["mass"] - 2) < 1e-12
    assert u["partial"]["rim"] > v["partial"]["rim"]
    assert u["exterior"]["clearance"] > 0
    assert v["enclosed"]["C_null_response"][0] < 0
    for row in (u, v):
        n = row["annulus"]
        assert n["required_eta_mean_mu"] > n["dial_mean_mu"]
        assert all(o["margin"] > 0.01 for o in n["endpoints"])


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
