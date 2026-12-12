"""Separate the bulk translation line from the well splitting."""

from math import atan, sqrt
import numpy as np

from .apparatus import D, fibre, shapes, prices
from .certify import difference, ratio, scaled, solve
from .travel import profile

K = 2 * atan(0.1)


def components(n):
    c, s, d = 1, 0, 1
    for _ in range(n):
        c, s, d = 99 * c - 20 * s, 20 * c + 99 * s, 101 * d
    assert c * c + s * s == d * d
    return c, s, d


def mass(gains):
    # For a common additive dial p,2p,3p, calibrate the first two gains.
    # Check all corners of the outward intervals.
    a, b, c = gains
    cs = []
    for x in a:
        for y in b:
            assert 2 * x < y < 4 * x
            e = (y * y - 4 * x * x) / (2 * (4 * x - y))
            cs.append((e, x * (x + 2 * e)))
    low, high = min(t[0] for t in cs), max(t[0] for t in cs)
    # e(x,y) decreases in x and increases in y on the tested domain.
    minres = c[0] * (c[0] + 2 * low) - 9 * a[1] * (a[1] + 2 * high)
    maxres = c[1] * (c[1] + 2 * high) - 9 * a[0] * (a[0] + 2 * low)
    miss = [minres, maxres]
    assert not (minres <= 0 <= maxres)
    cap = float((low + high) / 2)
    p = float(sum(t[1] for t in cs) / 4)
    forecast = sqrt(cap**2 + 9 * p) - cap
    return dict(
        rest_from_two=float(cap),
        third_prediction=forecast,
        third_squared_miss_x1e36=scaled(miss, 36),
    )


def probe(p, a2, width):
    base, t = fibre(p, a2, width)
    centre = np.repeat(
        [sum((8 - i) * v for i, v in enumerate(g)) / 9 for g in shapes(width)], 3
    )
    rows, gains = [], []
    for n in range(4):
        c, s, d = components(n)
        r = base * d + c * (t + t.T)
        # Bloch coefficient exp(i k x), x the left end.
        i = s * (t.T - t)
        assert np.max(abs(r / d - base)) <= D and np.max(abs(i / d)) <= D
        v, e, log = solve(r, i, int(D * d), True)
        if not n:
            u, ref = v, e
            places = np.cumsum(
                np.array([(0, *g) for g in shapes(width)]), axis=1
            ) + np.arange(9)
            log["profile"] = profile(p, places, abs(v.reshape(-1, 3)) ** 2)
            log["compact_probability"] = float(sum(abs(u[:3]) ** 2))
            log["minority"] = list((abs(v.reshape(-1, 3)) ** 2).sum(axis=0))
        else:
            z = u * np.exp(1j * n * K * centre)
            accepted = abs(v.conj() @ z) ** 2
            full = float((z.conj() @ ((r + 1j * i) / (D * d)) @ z).real) - float(ref[1])
            gain = difference(e, ref)
            gains.append(gain)
            assert gain[0] > 0 and full > gain[1] and accepted > 0.99
            # The opposite sign of momentum reverses the complex wave.
            assert (
                np.linalg.norm(
                    ((r - 1j * i) / (D * d)) @ v.conj() - float(e[1]) * v.conj()
                )
                < 1e-10
            )
            log.update(
                k=n * K,
                gain_x1e24=scaled(gain, 24),
                accepted=float(accepted),
                all_lines_gain=full,
            )
        rows.append(log)
    return dict(lines=rows, mass_fit=mass(gains)), gains


def splitting(p):
    # Diagonal cost of a gap when taking the infimum among the three
    # minority locations. A trial with definite minority has that cost.
    _, raw = prices(p, -3 * p)
    return [list(x) for x in ((raw[:, 1:9] - raw[:, 0, None]) // (36**2 // 3))]


def scan(a2, width):
    n, g = probe(0, a2, width)
    p, h = probe(1, a2, width)
    return dict(
        a2=a2,
        width=width,
        N=n,
        P=p,
        gain_ratios_P_over_N_x1e8=[scaled(ratio(y, x), 8) for x, y in zip(g, h)],
    )
