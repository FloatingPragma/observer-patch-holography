"""Recover a static spherical exterior on supplied controls from two surface traces."""

import json
from fractions import Fraction as F

from mpmath import mp

from .rail_radial import peel
from .rail_sphere import send


def shell(d0, d1, gamma):
    if d0 <= d1:
        raise ValueError("missing angular contrast")
    return (d0 - d1) / 2, (2 - 2 * gamma - d0) / (d0 - d1)


def curvature(surface, second):
    u, w = surface
    v, y = second
    if not w or v == u:
        raise ValueError("unresolved mass branch or coincident optical levels")
    z = y / w
    return (z * z * (1 - 2 * y) - v / u * (1 - 2 * w)) / (1 - v / u)


def fit(traces, dt, tolerance):
    """Use the first six samples per degree. Index from the screen inwards."""
    d0, k = peel(traces[0][:6], 3)
    d1, l = peel(traces[1][:6], 3)
    if any(abs(v - k[0]) > tolerance for v in k + l):
        raise ValueError("inconsistent adjacent optical couplings")
    gamma = mp.sqrt(k[0])
    dx = dt / mp.sqrt(gamma)
    data = [shell(a, b, gamma) for a, b in zip(d0, d1, strict=True)]
    u, w = data[0]
    radius = dt / mp.sqrt(u)
    if all(abs(y) < tolerance for _, y in data):
        w = mp.mpf(0)
        s = [1 / mp.sqrt(v) for v, _ in data]
        z = (s[0] + s[2]) / (2 * s[1])
        if z < 1 - tolerance:
            raise ValueError("vacuum recurrence outside nonnegative curvature family")
        b2 = gamma * mp.acosh(max(z, 1)) ** 2
        q = b2 / (u + b2)
    else:
        if w <= tolerance:
            raise ValueError("varying or negative exterior mass")
        q = curvature(data[0], data[1])
    if q < -tolerance or 1 - 2 * w - q <= 0:
        raise ValueError("outside a static patch with nonnegative cosmological term")
    if abs(q) < tolerance:
        q = mp.mpf(0)
    return radius, radius * w, q / radius**2, dx


def geometry(R, m, h, dx, n):
    """Integrate 1/F from the inner locations to the receiver."""

    def F0(r):
        return 1 - 2 * m / r - h * r * r

    f = F0(R)
    if not (R > 0 and m >= 0 and h >= 0 and f > 0):
        raise ValueError("positive static screen and increasing radii required")
    if m:
        if h:
            roots = mp.polyroots([h, 0, -1, 2 * m], maxsteps=500)
            small = min(t for t in roots if t > 0)

            def distance(r):
                return mp.sqrt(f) * sum(
                    mp.log(abs((R - a) / (r - a))) / (2 * m / a**2 - 2 * h * a)
                    for a in roots
                )
        else:
            small = 2 * m

            def distance(r):
                return mp.sqrt(f) * (R - r + 2 * m * mp.log((R - 2 * m) / (r - 2 * m)))

        radii = [R]
        for j in range(1, n):
            y = radii[-1]
            v = mp.findroot(
                lambda r, j=j: distance(r) - j * dx, (y, y - dx * F0(y) / mp.sqrt(f))
            )
            assert small < v < y
            radii.append(v)
    elif h:
        radii = [
            mp.tanh(mp.atanh(R * mp.sqrt(h)) - i * dx * mp.sqrt(h / f)) / mp.sqrt(h)
            for i in range(n)
        ]
    else:
        radii = [R - i * dx for i in range(n)]
    assert all(r > 0 and F0(r) > 0 for r in radii)
    return radii, [mp.sqrt(F0(r) / f) for r in radii]


def trials(R, m, h, dt, dx, n, stretch=False):
    r, N = geometry(R, m, h, dx, n)
    # Generate r''/r and the scalar curvature term separately.
    f = 1 - 2 * m / R - h * R**2
    base = [
        dt**2
        * (
            (1 - 2 * m / a - h * a * a) * (2 * m / a**2 - 2 * h * a) / (f * a)
            + 2 * h * b * b
        )
        for a, b in zip(r, N, strict=True)
    ]
    U = [(dt * b / a) ** 2 for a, b in zip(r, N, strict=True)]
    if stretch:
        r[2] *= mp.mpf(6) / 5
        N[2] *= mp.mpf(6) / 5
    gamma = (dt / dx) ** 2
    signals = []
    for degree, mu in [(0, 0), (1, 0), (2, 0), (0, mp.mpf(3) / 2)]:
        d = [
            2 - 2 * gamma - v - degree * (degree + 1) * u - (dt * mu * b) ** 2
            for v, u, b in zip(base, U, N, strict=True)
        ]
        signals.append(send(d[::-1], gamma, [0] * (n - 1) + [1], 2 * n + 6))
    return signals, r, N


def predict(R, m, h, dt, dx, n):
    radii, rates = geometry(R, m, h, dx, n)
    gamma = (dt / dx) ** 2
    signals = []
    for degree, mu in [(0, 0), (1, 0), (2, 0), (0, mp.mpf(3) / 2)]:
        diagonals = [
            2
            - 2 * gamma
            - (dt * b / a) ** 2 * (2 * m / a + degree * (degree + 1))
            - (dt * mu * b) ** 2
            for a, b in zip(radii, rates, strict=True)
        ]
        signals.append(send(diagonals[::-1], gamma, [0] * (n - 1) + [1], 2 * n + 6))
    return signals, radii, rates


def check(name, R, m, h, stretch=False):
    n = 6
    dt = mp.mpf(1) / 8
    dx = mp.mpf(1) / 2
    measured, rad, rates = trials(R, m, h, dt, dx, n, stretch)
    recovered = fit(measured, dt, mp.mpf("1e-50"))
    assert max(
        abs(a - b) for a, b in zip(recovered, (R, m, h, dx), strict=True)
    ) < mp.mpf("1e-47")
    Y, rr, nn = predict(*recovered[:3], dt, recovered[3], n)
    reserved = [
        max(abs(a - b) for a, b in zip(u[start:], v[start:], strict=True))
        for u, v, start in zip(measured, Y, (6, 6, 0, 0), strict=True)
    ]
    assert max(reserved[:3]) < mp.mpf("1e-45")
    assert bool(reserved[3] > mp.mpf("1e-45")) == stretch

    def short(t):
        return "0" if abs(t) < mp.mpf("1e-45") else mp.nstr(t, 24)

    return {
        "name": name,
        "screen_interval": str(dt),
        "traces": [[mp.nstr(z, 75) for z in series] for series in measured],
        "inferred": dict(
            zip(("R", "m", "H2", "optical_step"), map(short, recovered), strict=True)
        ),
        "predicted_radii": list(map(short, rr)),
        "observed_radii": list(map(short, rad)),
        "clock_ratios": list(map(short, rates)),
        "predicted_clock_ratios": list(map(short, nn)),
        "reserved_max_error_by_trace": list(map(short, reserved)),
        "proper_acceleration_outward": short(
            (m / R**2 - h * R) / mp.sqrt(1 - 2 * m / R - h * R**2)
        ),
    }


def exact():
    R, r, m, h, dt, gamma = map(F, ["10", "8", "1/2", "1/625", "1/8", "1/16"])

    def data(x):
        f = 1 - 2 * m / x - h * x * x
        v = dt**2 * f / ((1 - 2 * m / R - h * R**2) * x**2)
        a = 2 - 2 * gamma - 2 * v * m / x
        return (a, a - 2 * v)

    raw = [data(x) for x in (R, r)]
    records = [shell(a, b, gamma) for a, b in raw]
    assert curvature(*records) == h * R**2 and records[0][1] == m / R
    return {
        "diagonals": [list(map(str, t)) for t in raw],
        "u_and_w": [list(map(str, t)) for t in records],
        "q": str(curvature(*records)),
    }


def make():
    with mp.workdps(100):
        R = mp.mpf(10)
        h = mp.mpf(1) / 625
        m = mp.mpf(1) / 2
        zero = mp.mpf(0)
        return {
            "scope": "2b. Supplied static spherical controls. Optical fit from two surface traces, time in proper units of the outer receiver. No OPH source or curvature inferred.",
            "record_order": ["monopole", "dipole", "quadrupole", "massive monopole"],
            "used_prefix": [6, 6, 0, 0],
            "exact_local_algebra": exact(),
            "cases": [
                check("flat", R, zero, zero),
                check("vacuum", R, zero, h),
                check("mass only", R, m, zero),
                check("mass and vacuum", R, m, h),
                check("same light, changed clock", R, m, h, True),
            ],
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
