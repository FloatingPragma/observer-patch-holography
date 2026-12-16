"""A timed oblique path and a proper-volume bound on the same exterior shell."""

from math import sqrt
from pathlib import Path
import json

from flint import acb, arb, arb_mat, ctx
import numpy as np
from scipy.integrate import quad

from . import crossed_tags as tags
from . import tag_bearing as beam

OUT = Path(__file__).with_suffix(".json")
U, V = tags.U, tags.V
K = 1 / 240
ALPHA = 64 / 45
SENDS = (-0.1684, -0.1664, -0.1674)


def constants():
    """Closed primitives for the blank weights, evaluated by real ball arithmetic."""
    k = arb(1) / 240

    def values(r):
        h = 1 - r * r
        s = (1 - k * h / (r * r)).sqrt()
        z = r * s
        return (
            z.atanh(),
            -1 / ((1 + k) * z),
            1 / h.sqrt(),
            s / h + 2 * (s.atanh() - s),
            -((1 + k) / s + s) / k,
        )

    lo, hi = values(arb(U)), values(arb(V))
    d, w, n, e, f = [y - x for x, y in zip(lo, hi, strict=True)]
    return d, w, n, e / d - f / w


def certificate():
    """x=h/r². The derivative bound and the weights cover closed intervals."""
    with ctx.workprec(128):
        d, w, n, c = constants()
        k = arb(1) / 240
        a = arb(64) / 45
        assert float(a) == ALPHA
        assert d > 0 and w > 0 and n > 0 and c > 0
        assert arb("6.16640658") < c < arb("6.16640660")
        cells = 512
        half = arb(6) / cells
        for j in range(cells):
            x = arb(3 + 6 * (2 * j + 1) / cells, float(half))
            p = 1 - k * x
            t = (x / p).sqrt()
            g = (1 + x).sqrt() ** 3 / x
            gp = g * (x - 2) / (2 * x * (1 + x))
            theta = k * (1 + x).sqrt() ** 3
            # t'/t = 1/(2xp)
            slope = n * (
                t / d * ((1 + p) * gp - k * g + ((1 + p) * g + a) / (2 * x * p))
                - t**3 / w * (3 * theta / (2 * (1 + x)) + 3 * (theta + a) / (2 * x * p))
            )
            assert p > 0 and slope > arb(1) / 10
        return dict(
            duration=float(d),
            aim_weight=float(w),
            shell_weight=float(n),
            multiplier=float(c),
            cells=cells,
            derivative_lower=0.1,
        )


def weights(r, cal):
    h = 1 - r * r
    p = 1 - K * h / r**2
    return np.array(
        [
            1 / (cal["duration"] * h * sqrt(p)),
            1 / (cal["aim_weight"] * r**2 * p**1.5),
            r / (cal["shell_weight"] * h**1.5),
        ]
    )


def integral(f):
    return quad(f, U, V, epsabs=2e-13, epsrel=2e-13)[0]


def g(r):
    return 1 / (r * (1 - r * r))


def slopes(m, y, cal):
    # y=delta log(N/N_u)+g m. The additive normalization cancels from the score.
    def optical(r):
        phi, omega, _ = weights(r, cal)
        theta = K / r**3
        return (phi * ((2 * g(r) - theta) * m(r) - y(r)), omega * (theta * m(r) - y(r)))

    volume = integral(lambda r: weights(r, cal)[2] * m(r))
    trip, aim = [integral(lambda r: optical(r)[i]) for i in (0, 1)]
    return dict(
        shell=volume,
        log_half_trip=trip,
        log_aim=aim,
        score=trip - aim,
        deficit=cal["multiplier"] * volume - (trip - aim),
    )


def controls(cal):
    def one(r):
        return 1.0

    def up(r):
        return 1.0 + r - U

    def rising(r):
        return g(U) + r - U

    def constant(r):
        return g(U)

    return dict(
        equal=slopes(one, constant, cal),
        changed_space=slopes(up, constant, cal),
        changed_clock=slopes(one, rising, cal),
        wrong_boost=slopes(one, lambda r: g(U) - r + U, cal),
    )


def bump(r):
    """Small conformal change preserving the two entire boundaries."""
    mid = (U + V) / 2
    half = (V - U) / 2
    x = (r - mid) / half
    q = sqrt(1 - r * r)
    scale = half**2 / (4 * sqrt(1 - mid * mid) * (1 - 2 * mid * mid))
    dg = -8 * x * (1 - x * x) ** 3 / half
    ddg = 8 * (7 * x * x - 1) * (1 - x * x) ** 2 / half**2
    b = scale * q * dg / r**2
    return b, scale * q * ddg / r**2 - b * (r / q**2 + 2 / r)


def hidden(cal):
    def m(r):
        psi, dp = bump(r)
        return 1 - r * r * (1 - r * r) * dp - r**3 * psi

    def y(r):
        return g(U) + (m(r) - 1) * g(r) + bump(r)[0] / (1 - r * r)

    def strength(r):
        psi, dp = bump(r)
        return 1 + r * r * (1 - 2 * r * r) * dp + 2 * r**3 * psi

    return dict(
        **slopes(m, y, cal),
        releases=[strength(r) for r in (U, (U + V) / 2, V)],
        mass_profile=[m(r) for r in (U, (U + V) / 2, V)],
    )


def two_aims():
    """Two launch angles, both arrivals and S match despite every radial sign."""
    with ctx.workprec(128):
        d, _, z, c = constants()
        k = arb(1) / 240
        gu, gv = arb(64) / 15, arb(8) / 3

        def column(j):
            def profiles(r):
                x = 4 * r - 1
                f = 1 - (1 - x) ** 6
                h = 1 - (1 + 5 * x) * (1 - x) ** 5
                return ((1, gu), (0, f), (0, h), (x**6, 0), (f, 0))[j]

            def integral(kernel):
                def product(r, analytic):
                    m, y = profiles(r)
                    return kernel(r, m, y, analytic)

                return acb.integral(product, U, V).real

            def aim(pitch):
                def kernel(r, m, y, analytic):
                    cosine = (1 - pitch * (1 - r**2) / r**2).sqrt(analytic=analytic)
                    return (pitch * m / r**3 - y) / (r**2 * cosine**3)

                return integral(kernel)

            def shell(r, m, _y, analytic):
                return m * r / (1 - r**2).sqrt(analytic=analytic) ** 3

            def time(r, m, y, analytic):
                h = 1 - r**2
                p = 1 - k * h / r**2
                return ((1 + p) * m / (r * h) - y) / (h * p.sqrt(analytic=analytic))

            m, y = profiles(arb(V))
            return [
                integral(shell) / z,
                aim(k),
                aim(2 * k),
                y - gv * m,
                integral(time) / d,
            ]

        rows = list(zip(*(column(i) for i in range(5)), strict=True))
        matrix = arb_mat([row[:-1] for row in rows[:4]])
        tenth = arb(1) / 10
        rhs = arb_mat([[-row[-1] * tenth] for row in rows[:4]])
        result = matrix.solve(rhs)
        a, b, c1, d1 = (result[i, 0] for i in range(4))
        diff = sum(v * t for v, t in zip(rows[4], [a, b, c1, d1, tenth], strict=True))
        lo = 1 + a + (arb(15) / 256) * 24 * (b - gu * tenth)
        hi = 1 + a + tenth + d1 - (arb(3) / 16) * 24 * gv * d1
        assert a < 0 and b > 0 and c1 > 0 and d1 > 0
        assert diff < -arb("0.22") and lo > 0 and hi < 0
        return dict(
            coefficients=[float(x) for x in (a, b, c1, d1)],
            score=float(c + diff),
            deficit=float(-diff),
            releases=[float(lo), float(hi)],
        )


def stability():
    """An integral bound for absolute strength error from the same deficit."""
    with ctx.workprec(128):
        d, w, z, c = constants()
        k, a = arb(1) / 240, arb(64) / 45
        u, v = arb(U), arb(V)

        def primitive(r):
            h = 1 - r**2
            lroot = (1 - k * h / r**2).sqrt()
            t = r * lroot
            phi = t.atanh() / d
            omega = -1 / ((1 + k) * t * w)
            mass = (
                (lroot / h + 2 * (lroot.atanh() - lroot)) / d
                + ((1 + k) / lroot + lroot) / (k * w)
                + a * (phi - omega)
            )
            volume = 1 / (h.sqrt() * z)
            return (mass - c * volume, omega - phi, volume, phi)

        size = 512
        lower, upper = primitive(u), primitive(v)
        limit = arb(71) / 10
        for j in range(size):
            near_left = 2 * j < size
            edge = u + (v - u) * (j + int(near_left)) / size
            base = lower if near_left else upper
            # F / (cumulative measure from the nearer rim) is smallest at
            # the cell endpoint farther from that rim, by concavity.
            A, B, volume, time = [
                x - y for x, y in zip(primitive(edge), base, strict=True)
            ]
            if not near_left:
                volume, time = -volume, -time
            assert A > 0 and B > 0 and volume > 0 and time > 0
            r = arb(U + (V - U) * (j + 0.5) / size, (V - U) / (2 * size))
            h = 1 - r * r
            q = h.sqrt()
            end = u if near_left else v
            qe = (1 - end**2).sqrt()
            # Every term below is divided by distance from that rim.
            beta = (r + end) / (q * qe * (q + qe) * z)
            min_phi = 1 / ((1 - (u if near_left else r) ** 2) * d)
            am = beta * A / volume
            aq = min_phi * B / time
            t = (r - u) / (v - u) if near_left else (v - r) / (v - u)
            other = (v - r) / (v - u) if near_left else (r - u) / (v - u)
            weighted = t * (3 - 2 * t) / (v - u)
            same = beta * t * (v - u)
            opposite = other**2 * (3 - 2 * other)
            dev = weighted * (1 - same) + opposite * beta
            g = 1 / (r * h)
            q_error = 6 * other * r**2 * h / (v - u) ** 2
            m_error = dev + q_error * (g + a)
            assert am > 0 and aq > 0
            assert m_error < limit * am and q_error < limit * aq
        return dict(cells=size, absolute_error_per_deficit=7.1)


def report():
    cal = certificate()
    timing = tags.report()
    trial = []
    for f in timing["forecasts"]:
        e = f["energy"]
        trial.append(
            dict(
                energy=e,
                width=f["width"],
                shift=f["shift"],
                score_times_eta=cal["multiplier"] * e / 4,
            )
        )
    return dict(
        scope="Conditional first variations on stationary spherical collars. Only E uses the signed v4 preparation.",
        sends=SENDS,
        azimuth=beam.integrals()["azimuth"],
        weights=cal,
        controls=controls(cal),
        hidden=hidden(cal),
        two_aims=two_aims(),
        stability=stability(),
        predictions=trial,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
