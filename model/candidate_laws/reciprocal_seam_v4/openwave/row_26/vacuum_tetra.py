"""Ten squared ranges on each of two small constant-curvature caps."""

from itertools import combinations
import json
from pathlib import Path

from mpmath import mp

OUT = Path(__file__).with_suffix(".json")
EDGES = tuple(combinations(range(4), 2))
RADII = (".02", ".04")
AXES = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def sine(k, r):
    if not k:
        return r
    w = mp.sqrt(abs(k))
    return (mp.sin if k > 0 else mp.sinh)(w * r) / w


def inverse(k, x):
    if not k:
        return x
    w = mp.sqrt(abs(k))
    return (mp.asin if k > 0 else mp.asinh)(w * x) / w


def calibration(k, r, length=False):
    """Common edge, radial coefficient, curvature sensitivity, offset sensitivity."""
    d = 2 * inverse(k, mp.sqrt(mp.mpf(2) / 3) * sine(k, r))
    gamma = 2 * d * sine(k, 2 * r) / (r * sine(k, d))
    a = (4 * gamma * r * r - 6 * d * d) / k if k else -16 * r**4 / 9
    b = 12 * d - 8 * r * gamma if length else 6 - 4 * gamma
    return d, gamma, a, b


def contrast(z, gamma):
    return sum(z[4:]) - gamma * sum(z[:4])


def linear(k, observations, length=False):
    matrix, measure, noise = [], [], []
    for radius, z in zip(RADII, observations, strict=True):
        r = mp.mpf(radius)
        d, gamma, a, b = calibration(k, r, length)
        matrix.append([a, b])
        change = [x - x0 for x, x0 in zip(z, [r * r] * 4 + [d * d] * 6, strict=True)]
        measure.append(contrast(change, gamma))
        noise.append(6 + 4 * abs(gamma))
    inv = mp.matrix(matrix) ** -1
    return (
        *list(inv * mp.matrix(measure)),
        sum(abs(inv[0, i]) * noise[i] for i in range(2)),
    )


def gram(k, z):
    r = list(map(mp.sqrt, z[:4]))
    g = mp.eye(4)
    for (i, j), a in zip(EDGES, z[4:], strict=True):
        h = sine(k, mp.sqrt(a) / 2) ** 2 - sine(k, (r[i] - r[j]) / 2) ** 2
        g[i, j] = g[j, i] = 1 - 2 * h / (sine(k, r[i]) * sine(k, r[j]))
    return g


def recover(k0, observations, length=False):
    """Local numerical inversion. Validate rank and positivity on the simple branch."""

    def correct(z, c):
        return [(mp.sqrt(x) - c) ** 2 if length else x - c for x in z]

    def equations(k, c):
        return [mp.det(gram(k, correct(z, c))) for z in observations]

    k, c = mp.findroot(equations, (k0, 0), tol=mp.mpf("1e-32"))
    for z in observations:
        g = gram(k, correct(z, c))
        assert min(mp.det(g[:i, :i]) for i in range(1, 4)) > 0
        assert abs(mp.det(g)) < mp.mpf("1e-28")
    return k, c


def simulate(k, r, t, c, length=False):
    """Synthetic geometry only. Independent radial and bearing changes."""
    radii = [r * (1 + t * z / 50) for z in (1, -2, 3, -4)]
    axes = []
    for i, v in enumerate(AXES):
        u = mp.matrix(v)
        u[(i + 1) % 3] += t * (2 * i + 1) / 60
        axes.append(u / mp.norm(u))
    distances = radii.copy()
    for i, j in EDGES:
        x, y = radii[i], radii[j]
        dot = mp.fdot(axes[i], axes[j])
        if k:
            w = mp.sqrt(abs(k))
            cs = mp.cos if k > 0 else mp.cosh
            value = cs(w * x) * cs(w * y) + k * sine(k, x) * sine(k, y) * dot
            d = (mp.acos if k > 0 else mp.acosh)(value) / w
        else:
            d = mp.norm(x * axes[i] - y * axes[j])
        distances.append(d)
    return [(d + c) ** 2 if length else d * d + c for d in distances]


def report():
    panels = []
    with mp.workdps(60):
        for k in (-1, 0, 1):
            radii = list(map(mp.mpf, RADII))
            controls = []
            for length in (False, True):
                for sign in (-1, 1):
                    t = mp.mpf(sign) / 1000
                    c = t / (10**6 if length else 10**7)
                    data = [simulate(k + t, r, t, c, length) for r in radii]
                    dk, b, gain = linear(k, data, length)
                    kh, ch = recover(k, data, length)
                    controls.append(
                        dict(
                            offset_unit="length" if length else "squared",
                            delta_k=float(t),
                            offset=float(c),
                            squared_ranges=[[mp.nstr(x, 40) for x in z] for z in data],
                            linear_delta_k=float(dk),
                            linear_offset=float(b),
                            linear_gain_per_squared_error=float(gain),
                            recovered_delta_k=float(kh - k),
                            recovered_offset=float(ch),
                        )
                    )
            panels.append(
                dict(
                    k=k,
                    calibration=[list(map(float, calibration(k, r))) for r in radii],
                    controls=controls,
                )
            )
    return dict(
        scope="Synthetic geodesic ranges on one Riemannian slice. No physical ruler calibration.",
        radii=RADII,
        calibration_order="edge, radial coefficient, dL/dK, dL/d squared offset",
        pairs="01 02 03 04 12 13 14 23 24 34",
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
