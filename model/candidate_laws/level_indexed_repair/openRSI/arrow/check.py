"""Check the six-qubit cells in their physical Z basis. No repair records are used."""

from cmath import exp
from collections import Counter
from itertools import product
from math import cos, prod, sin, sqrt

SIGNS = (1, -1)
POINTERS = tuple(product(SIGNS, repeat=3))
DATES = (0.43, 0.81, 1.24)


def coupling(n, j):
    return 1 + (j - 0.5) / n


def checks(cell):
    """Four commuting Z checks in A_S,D_S,A_T,D_T,A_R,D_R order."""
    _, ds, at, dt, ar, dr = cell
    return ds, dt, at * ar, at * dr


def energies(pointers, z, a, flip):
    n = len(a)
    energy = 0.0
    failed = 0
    for j, (aj, zj) in enumerate(zip(a, z, strict=True), 1):
        cell = (aj, 1, zj, 1, zj, -zj if flip else zj)
        failed += checks(cell).count(-1)
        g = coupling(n, j)
        for pointer, u, v in zip(pointers, cell[::2], cell[1::2], strict=True):
            energy += pointer * (g * u - (g - 1 / n) * v)
    assert failed == (n if flip else 0)
    return energy


def labels(n):
    """A fixed, entangled, nonuniform pure label vector."""
    raw = [complex(3 + j % 3, (j * j + 1) % 5 - 2) for j in range(2**n)]
    assert raw[0] * raw[3] != raw[1] * raw[2]
    norm = sqrt(sum(abs(x) ** 2 for x in raw))
    return [x / norm for x in raw]


def visibility(branches):
    """Twice each reduced pointer off-diagonal, in magnitude."""
    result = []
    for j in range(3):
        coherence = 0j
        for (signs, z), amplitudes in branches.items():
            if signs[j] == 1:
                other = signs[:j] + (-1,) + signs[j + 1 :]
                bra = branches[other, z]
                coherence += sum(
                    u * v.conjugate() for u, v in zip(amplitudes, bra, strict=True)
                )
        result.append(2 * abs(coherence))
    return result


def predicted(gs, label, t, flip):
    def average(weights):
        return abs(
            sum(
                abs(c) ** 2
                * exp(-2j * t * sum(f * s for f, s in zip(weights, z, strict=True)))
                for z, c in label.items()
            )
        )

    n = len(gs)
    slow = [2 * g - 1 / n if flip else 1 / n for g in gs]
    return abs(prod(cos(2 * g * t) for g in gs)), average(gs), average(slow)


def walsh(values):
    """Change between the X and Z bases of all A_S registers."""
    a = list(values)
    step = 1
    while step < len(a):
        for start in range(0, len(a), 2 * step):
            for i in range(start, start + step):
                x, y = a[i], a[i + step]
                a[i], a[i + step] = x + y, x - y
        step *= 2
    norm = sqrt(len(a))
    return [v / norm for v in a]


def histories(e, n):
    """Coarse projectors preserve interference within each k eigenspace."""
    states = {(): [1 / sqrt(len(e))] * len(e)}
    joint = Counter()
    times = (0.0,) + DATES
    for t, u in zip(times[:-1], times[1:], strict=True):
        phases = [exp(-1j * (u - t) * v) for v in e]
        after = {}
        for prefix, v in states.items():
            out = walsh(x * y for x, y in zip(v, phases, strict=True))
            if u == DATES[-1]:
                for mask, x in enumerate(out):
                    joint[prefix + (mask.bit_count(),)] += abs(x) ** 2
                continue
            for k in range(n + 1):
                after[prefix + (k,)] = walsh(
                    x if i.bit_count() == k else 0j for i, x in enumerate(out)
                )
        states = after
    assert len(joint) == (n + 1) ** len(DATES)
    return joint


def probability(gs, t, mask):
    return prod(
        (sin(g * t) if (mask >> i) & 1 else cos(g * t)) ** 2
        for i, g in enumerate(reversed(gs))
    )


def comparison(n):
    gs = [coupling(n, j) for j in range(1, n + 1)]
    strings = tuple(product(SIGNS, repeat=n))
    label = dict(zip(strings, labels(n), strict=True))
    reference = None
    vis = []
    for flip in (False, True):
        energy = {
            (s, z): [energies(s, z, a, flip) for a in strings]
            for s, z in product(POINTERS, strings)
        }
        for e in energy.values():
            seen = histories(e, n)
            if reference is None:
                reference = seen
                assert abs(sum(reference.values()) - 1) < 1e-11
            assert max(abs(x - reference[k]) for k, x in seen.items()) < 1e-11
        for t in DATES:
            branches = {
                (s, z): [label[z] * exp(-1j * t * v) / sqrt(8 * 2**n) for v in e]
                for (s, z), e in energy.items()
            }
            measured = visibility(branches)
            theory = predicted(gs, label, t, flip)
            assert (
                max(abs(x - y) for x, y in zip(measured, theory, strict=True)) < 1e-11
            )
            if t == DATES[0]:
                vis.append(measured)
            # One k measurement at date t, without intervening projections.
            observed, expected = Counter(), Counter()
            for amps in branches.values():
                for mask, x in enumerate(walsh(amps)):
                    observed[mask.bit_count()] += abs(x) ** 2
            for mask in range(2**n):
                expected[mask.bit_count()] += probability(gs, t, mask)
            assert max(abs(observed[k] - expected[k]) for k in expected) < 1e-11
        assert len(energy) == 8 * 2**n
    assert vis[0][2] - vis[1][2] > 0.3
    # Resolving the first count into individual X results changes this history.
    first = sum(p for (k, _, _), p in reference.items() if k == 1)
    assert abs(first - sum(probability(gs, DATES[0], 1 << i) for i in range(n))) < 1e-11
    coarse = sum(p for (k, other, _), p in reference.items() if (k, other) == (1, 0))
    fine = sum(
        probability(gs, DATES[0], 1 << i) * probability(gs, DATES[1] - DATES[0], 1 << i)
        for i in range(n)
    )
    assert abs(coarse - fine) > 0.01
    print(n, "cells | S,T,R at", DATES[0], *(round(x, 6) for x in vis[0]))
    print(
        "R flipped",
        round(vis[1][2], 6),
        "| k=1 then 0",
        round(coarse, 6),
        round(fine, 6),
    )


def large_grid():
    n = 64000
    gs = [coupling(n, j) for j in range(1, n + 1)]
    dates = (32, 36, 40)
    for t in dates:
        assert 32 <= t and t**3 <= n
        for m in (2, 4, 8):
            mean = sum(exp(1j * m * g * t) for g in gs) / n
            bound = 1 / (n * sin(m * t / (2 * n)))
            assert abs(mean) <= bound + 1e-12 and bound <= 4 / (m * t)
        assert sum(cos(2 * g * t) ** 4 for g in gs) / n <= 13 / 32
        for sign in SIGNS:
            for q in dates:
                delay = t - sign * q
                response = sum(cos(2 * g * delay) for g in gs) / n
                if delay == 0:
                    assert response == 1
                else:
                    assert abs(response) <= 2 / abs(delay)
                    assert abs(response) <= (0.5 if sign == 1 else 1 / 32)
    print(n, "cells | phases 2,4,8 and both signed templates at 32,36,40")


def main():
    assert Counter(checks(c) for c in product(SIGNS, repeat=6)) == dict.fromkeys(
        product(SIGNS, repeat=4), 4
    )
    for n in (3, 4):
        comparison(n)
    large_grid()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
