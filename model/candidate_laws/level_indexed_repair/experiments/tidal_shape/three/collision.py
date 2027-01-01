"""An isolated two-body comparison as an independent test of the signal speed."""

from fractions import Fraction as Q
from itertools import product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def diff(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def shares(tracks):
    """Energy shares from intersection of two velocity chords, in any dimension."""
    a, b, c, d = tracks
    u, v, r = diff(a, b), diff(d, c), diff(d, b)
    uu, vv, uv = dot(u, u), dot(v, v), dot(u, v)
    det = uu * vv - uv * uv
    if not det:
        raise ValueError("Parallel or collapsed chords")
    p = Q(vv * dot(u, r) - uv * dot(v, r), det)
    q = Q(uu * dot(v, r) - uv * dot(u, r), det)
    if any(p * i + q * j != k for i, j, k in zip(u, v, r, strict=True)):
        raise ValueError("Skew lines")
    if min(p, q, 1 - p, 1 - q) <= 0:
        raise ValueError("Intersection outside the open segments")
    return p, 1 - p, q, 1 - q


def possibilities(tracks):
    """Return feasible squared slownesses. None denotes a continuous family."""
    speeds = [dot(v, v) for v in tracks]
    if max(speeds) >= 1:
        raise ValueError("Outside radar domain")
    f = shares(tracks)
    x = [v * v for v in f]
    y = [a * b for a, b in zip(x, speeds)]
    answers = {}
    for pair in ((2, 3), (3, 2)):
        values = set()
        for i, j in enumerate(pair):
            if x[i] == x[j]:
                if y[i] != y[j]:
                    break
            else:
                values.add(Q(y[i] - y[j], x[i] - x[j]))
        else:
            if not values:
                return None
            if len(values) == 1:
                h2 = values.pop()
                if h2 > max(speeds):
                    mass = [h2 * a - b for a, b in zip(x, y)]
                    assert all(mass[i] == mass[j] for i, j in enumerate(pair))
                    answers[h2] = mass[0] / mass[1]
    assert len(answers) <= 1
    return answers


def sample(boost, angle, h):
    """Centre-of-momentum inputs with energies 20,37 and momenta of length 12."""
    velocity, gamma = boost
    assert gamma**2 * (1 - velocity**2) == 1
    x, y = angle
    assert x*x + y*y == 1
    coasts = ((20, 12, 0), (37, -12, 0), (20, 12*x, 12*y), (37, -12*x, -12*y))
    result = []
    for e, p, q in coasts:
        energy = gamma * (e + velocity * p)
        longitudinal = gamma * (p + velocity * e)
        assert energy**2 - longitudinal**2 - q*q == e*e - 144
        result.append((h * longitudinal / energy, h * q / energy, Q(0)))
    return result


def check():
    boosts = ((Q(3, 5), Q(5, 4)), (-Q(3, 5), Q(5, 4)), (Q(5, 13), Q(13, 12)))
    angles = ((Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (-Q(4, 5), -Q(3, 5)))
    gains = (Q(1), Q(21, 20), Q(11, 10))
    count = 0
    for boost, angle, h in product(boosts, angles, gains):
        tracks = sample(boost, angle, h)
        for turn, swap in product(range(3), (False, True)):
            rows = [v[turn:] + v[:turn] for v in tracks]
            if swap:
                rows[2:] = rows[2:][::-1]
            assert possibilities(rows) == {h*h: Q(16, 35)**2}
            count += 1
    print(count, "exact gain and mass-ratio reconstructions")
    assert possibilities(sample((Q(0), Q(1)), angles[0], Q(1))) is None
    tracks = sample(boosts[0], angles[0], Q(1))
    # Conservation alone still admits the same readings with changed masses.
    f = shares(tracks)
    assert f == (Q(136, 285), Q(149, 285), Q(20, 57), Q(37, 57))
    for h in gains:
        m = [w*w * (1 - dot(v, v) / h**2) for w, v in zip(f, tracks)]
        assert (sorted(m[:2]) == sorted(m[2:])) == (h == 1)
    # Rotate one chord off its incidence plane, then spoil just one speed.
    a, b, c, d = tracks
    try:
        shares([a, b, c, (d[0], d[1], Q(1, 100))])
    except ValueError as exc:
        assert str(exc) == "Skew lines"
    else:
        raise AssertionError("Off-plane fourth reading accepted")
    assert possibilities([a, b, c, (d[0], d[1] + Q(1, 100), 0)]) == {}
    # Recover a changing clock on different paired launches. No duration is supplied.
    samples = []
    for boost, angle, h, rate in zip(boosts, angles, gains, (1, 3, 2)):
        (h2,) = possibilities(sample(boost, angle, h))
        d_ab = Q(-7) * rate * h**2
        samples.append(d_ab / h2)
    assert samples == [-7, -21, -14]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
