"""Exact tests of the two detuning controls in DETUNING.md."""

from fractions import Fraction as F
from itertools import product


def moments(r, runs):
    d = h = u_total = v_total = variation = duration = 0
    for u, v, length in runs:
        assert u in (-1, 1) and v in (-1, 1) and length > 0
        duration += length
        u_total += u * length
        v_total += v * length
        change = (r * u - v) * length
        assert abs(change) == abs(u - r * v) * length
        d += change
        variation += abs(change)
        h = max(h, abs(d))
    assert variation >= abs(u_total - r * v_total)
    return duration, u_total, d, h, variation


def optimal(r, k, total):
    h = total * (1 - r * r) / (2 * k)
    for i in range(k + 1):
        v = (-1) ** i
        distance = (1 if i in (0, k) else 2) * h
        yield 1, v, distance / (1 - v * r)


def grid(n):
    """Fewest switches given a cap on |2D|. Initial and final sign free."""
    for cap in range(1, 4):
        states = {(0, 0): 0}
        for _ in range(n):
            nxt = {}
            for (d, prev), k in states.items():
                for v in (1, -1):
                    out = d + 1 - 2 * v
                    if abs(out) > cap:
                        continue
                    key = (out, v)
                    nxt[key] = min(nxt.get(key, n), k + int(prev != 0 and prev != v))
            states = nxt
        yield min((k for (d, _), k in states.items() if d == 0), default=None)


def extremal_field(r, runs):
    """Saturate the terminal level and variation bound with one jump."""
    _, _, d, h, _ = moments(r, runs)
    partial = [0]
    for u, v, dt in runs:
        partial.append(partial[-1] + (r * u - v) * dt)
    peak = max(partial, key=abs)
    last = 7 if d >= 0 else -7
    initial = last + (3 if peak >= 0 else -3)
    error = sum(
        (r * u - v) * dt * (initial if j < partial.index(peak) else last)
        for j, (u, v, dt) in enumerate(runs)
    )
    assert error == 7 * abs(d) + 3 * h


def check():
    for r, k in product([F(0), F(1, 5), F(1, 2), F(6, 7), F(99, 100)], range(1, 54)):
        runs = list(optimal(r, k, 1))
        assert moments(r, runs) == (1, 1, 0, (1 - r * r) / (2 * k), 1 - r * r)
        extremal_field(r, runs)
    r = F(1, 2)
    for n in (100, 104):
        coarse = list(optimal(r, n // 4, n))
        fine = [(1, v, 1) for v in [1, 1, -1, 1] * (n // 4)]
        assert all(dt.denominator == 1 for _, _, dt in coarse)
        assert moments(r, coarse) == (n, n, 0, F(3, 2), 3 * n // 4)
        assert moments(r, fine) == (n, n, 0, 1, 3 * n // 4)
        assert list(grid(n)) == [None, n // 2, n // 4]
        # Shift one boundary, leaving all counts and total duration unchanged.
        moved = list(fine)
        moved[1] = (1, 1, F(101, 100))
        moved[2] = (1, -1, F(99, 100))
        assert moments(r, moved)[:3] == (n, n, F(-1, 50))
        for runs in (fine, coarse, moved):
            extremal_field(r, runs)
        print(n, "windows, minimum changes at radii 1/2, 1, 3/2:", list(grid(n)))
    for signs in product(tuple(product((-1, 1), repeat=2)), repeat=6):
        _, u, d, h, _ = moments(r, [(a, b, 1) for a, b in signs])
        k = sum(a != b for a, b in zip(signs, signs[1:]))
        if not d:
            assert 2 * k * h >= (1 - r * r) * abs(u)
    gap1, gap2 = F(11, 3), F(8, 5)
    for elapsed, field in product(
        (F(0), F(2, 3), F(-3, 7)), (F(-97, 2), F(5, 8), F(12345))
    ):
        p = gap1 * elapsed + r * field
        q = gap2 * elapsed + field
        assert (2 * (p % 1) - (q % 1)) % 1 == ((2 * gap1 - gap2) * elapsed) % 1
        assert ((p - q) - (gap1 - gap2) * elapsed) == -field / 2
    # Separate phasors average to zero. Their simultaneous product is one.
    assert sum(1j**j for j in range(4)) == sum(1j ** (2 * j) for j in range(4)) == 0
    assert all((1j**j) ** 2 * (1j ** (2 * j)).conjugate() == 1 for j in range(4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
