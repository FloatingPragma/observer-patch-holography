"""Exact radical description of the two-cap clock mesh and its area/volume fiber."""

from decimal import Decimal, localcontext

D = Decimal
CENTER = D(45) / 32
POLAR = D(9) / 160
BELT = D(9) / 640
SHEAR_STEPS = (-1 / 32, -1 / 64, 1 / 64, 1 / 32)
REFERENCE = (D("0.4"), D("-0.2"), D(0))


def lengths(coeff):
    a, b, d = coeff
    return CENTER + POLAR * a, CENTER + POLAR * b, CENTER + BELT * d


def base(m):
    s5 = D(5).sqrt()
    sin1 = (10 - 2 * s5).sqrt() / 4
    sin2 = (10 + 2 * s5).sqrt() / 4
    r = m / (2 * sin1)
    base_area = 5 * r * r * sin2 / 2
    return r, base_area, (m * m - r * r).sqrt(), D(5) * (3 + s5) * m**3 / 12


def shape(length):
    with localcontext() as ctx:
        ctx.prec = 75
        u, d, m = length
        r, b, h0, v0 = base(m)

        def face(x):
            return (x * x - m * m / 4).sqrt()

        def high(x):
            return (x * x - r * r).sqrt()

        area = 5 * D(3).sqrt() * m * m + 5 * m / 2 * (face(u) + face(d) - 2 * face(m))
        volume = v0 + b / 3 * (high(u) + high(d) - 2 * h0)
        return area, volume


def material(name, t=0):
    with localcontext() as ctx:
        ctx.prec = 75
        t = D.from_float(t) if isinstance(t, float) else D(t)
        a, b, d = REFERENCE
        old = lengths(REFERENCE)
        if name in ("ordinary", "repeat", "mirror_ordinary"):
            out = old
        elif name == "oblique":
            out = lengths((a + t, b - t / 2, 3 * t / 4))
        elif name == "mixed":
            out = lengths((a + t / 2, b - t, -t))
        elif name in ("shear", "mirror_shear"):
            A, V = shape(old)
            m = CENTER + BELT * t
            r, base_area, h0, regular_v = base(m)
            h = h0 + 3 * (V - regular_v) / (2 * base_area)
            y = D(3).sqrt() * m / 2 + (A - 5 * D(3).sqrt() * m * m) / (5 * m)
            k = r * r - m * m / 4
            delta2 = y * y * (y * y - h * h - k) / (y * y - h * h)
            assert delta2 > 0 and h > delta2.sqrt()
            delta = delta2.sqrt()
            out = (
                (r * r + (h + delta) ** 2).sqrt(),
                (r * r + (h - delta) ** 2).sqrt(),
                m,
            )
            assert max(abs(z - x) for z, x in zip(shape(out), (A, V), strict=True)) < D(
                "1e-68"
            )
        else:
            raise ValueError(name)
        if name.startswith("mirror"):
            out = out[1], out[0], out[2]
        coeff = (
            (out[0] - CENTER) / POLAR,
            (out[1] - CENTER) / POLAR,
            (out[2] - CENTER) / BELT,
        )
        return out, coeff


def panels():
    return [
        ("ordinary", 0.0),
        ("repeat", 0.0),
        *[("shear", t) for t in SHEAR_STEPS],
        ("oblique", -1 / 32),
        ("oblique", 1 / 32),
        ("mirror_ordinary", 0.0),
        ("mirror_shear", 1 / 32),
    ]


def edge_group(e):
    return 0 if 0 in e else 1 if 3 in e else 2


def targets(coeff, edges):
    return [
        float(coeff[edge_group(e)] / (20 if edge_group(e) == 2 else 5)) for e in edges
    ]
