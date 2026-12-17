"""Shape-independent radius from signed pulse integrals and a separate test with three tags."""

import json

import sympy as sy

from .rail_incoming import incoming

s = sy.Symbol("s")


def packet():
    # Deliberately asymmetric. The function and first two derivatives vanish at both ends.
    return sy.Poly((1 - s**2) ** 4 * (1 + s / 4 + s**2 / 5), s)


def generate(radius, h, gains):
    """Supplied continuum reference on the incoming parameter."""
    f = packet()
    values = incoming(
        [f.diff((s, i)).as_expr() for i in range(3)], 1 / sy.Rational(radius), h
    )
    return [sy.Poly(g * v, s) for g, v in zip(gains, values, strict=True)]


def observe(profiles, beta, offset):
    def moment(f, k):
        integrand = sy.Poly((offset + s / beta) ** k / beta, s) * f
        anti = integrand.integrate()
        return anti.eval(1) - anti.eval(-1)

    return sy.Matrix([[moment(f, k) for k in range(3)] for f in profiles])


def centres(M):
    if any(not z for z in M[:, 0]):
        raise ValueError("zero signed integral")
    return [M[i, 1] / M[i, 0] for i in range(M.rows)]


def local(R, D):
    if R <= 0 or D <= 0:
        raise ValueError("nonpositive lag")
    z = 3 * (1 - R / D)
    if not 0 <= z < 1:
        raise ValueError("outside the static family")
    return R, z


def three_orders(M):
    mono, dip, quad = centres(M)
    return local(dip - mono, quad - mono)


def two_orders(M):
    mono, quad = centres(M)
    D = quad - mono
    e = M[1, 2] / M[1, 0] - M[0, 2] / M[0, 0] - 2 * D * mono
    if D <= 0:
        raise ValueError("nonpositive lag")
    return local(3 * e / (2 * D), D)


def samples(profiles, tags):
    return sy.Matrix([[f.eval(t) for f in profiles] for t in tags])


def compare(a, b):
    """Three simultaneous rows, with arbitrary stable column scales on each side."""
    if not a.det() or not b.det():
        raise ValueError("need independent readings")
    T = a.inv() * b
    if not T.is_upper or not T[0, 2]:
        raise ValueError("need distinct radii and triangular transfer")
    return 1 - T[0, 1] * T[1, 2] / (T[1, 1] * T[0, 2]), T


def bounds(R, D, eps):
    """Worst case using a rectangular enclosure of the two lags."""
    if min(R, D) <= 2 * eps:
        raise ValueError("inadequate timing resolution")
    return (
        3 * (1 - (R + 2 * eps) / (D - 2 * eps)),
        3 * (1 - (R - 2 * eps) / (D + 2 * eps)),
    )


def strings(M):
    return [list(map(str, row)) for row in M.tolist()]


def make():
    data = {}
    tags = [sy.Rational(j, 4) for j in (-2, 0, 1, 2, 3)]
    stations = [(3, 1, 11, [2, -3, 5]), (4, sy.Rational(5, 3), -7, [-7, 2, -4])]
    for h in [sy.S.Zero, sy.Rational(1, 36)]:
        reports = []
        replies = []
        for r, b, o, g in stations:
            f = generate(r, h, g)
            M = observe(f, b, o)
            A = samples(f, tags)
            replies.append(A)
            R, z = three_orders(M[:, :2])
            assert two_orders(M[[0, 2], :]) == (R, z) == (sy.Rational(r) / b, h * r * r)
            mu = centres(M)
            reports.append(
                {
                    "integrals": strings(M),
                    "three_channels_at_five_tags": strings(A),
                    "radius_per_local_unit": str(R),
                    "signed_centres": list(map(str, mu)),
                    "h_times_radius_squared": str(z),
                    "interval_at_centroid_error_0.001": list(
                        map(str, bounds(R, mu[2] - mu[0], sy.Rational(1, 1000)))
                    ),
                }
            )
        a, b = replies
        k, T = compare(a[:3, :], b[:3, :])
        assert k == sy.Rational(4, 3) and compare(b[:3, :], a[:3, :])[0] == 1 / k
        assert a[3:, :] * T == b[3:, :]
        data[str(h)] = {
            "receivers": reports,
            "transfer": strings(T),
            "second_over_first_radius": str(k),
            "reserved_rows_checked": 2,
        }
    return {
        "scope": "2a to 2b. Exact synthetic scalar pilot. The receiver uses signed moments or point samples. Neither the shape nor the gains are sent to the inverse. No native pilot assumed.",
        "central_parameters_for_replay_only": list(map(str, tags)),
        "charts": data,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
