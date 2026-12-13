"""A price read from local exchange signs, independent of the period phase."""

from itertools import combinations, product
import json
from math import cos, pi, remainder, sin, sqrt
from pathlib import Path

import numpy as np

from ..strings.study import amplitude, phases
from .bound import audit_line


def prices(n, t):
    """Exact mode formula evaluated at the supplied string parameter."""
    return np.array([2 * n / ((t - s) ** 2 + (n / 2) ** 2) for s in (1, 0)])


def low(n, k):
    """Lower string branch, with k the two-site translation angle."""
    r = sqrt(n * n + sin(k / 2) ** 2)
    return 4 * sin(k / 2) ** 2 * r / (n * (r + n * abs(cos(k / 2))))


def threshold(n, k):
    """Lower bound for a split into two or more noninteracting fragments at fixed cell angle."""
    if n < 2:
        raise ValueError("Need at least two constituents")
    y = 2 * sin(remainder(k, 2 * pi) / 4) ** 2
    return 8 * y / (n + sqrt(n * n - 2 * (n - 1) * y))


def tie(word, j):
    """Conditional full exchange. Distinct singles never pass each other."""
    x = list(word)
    k = (j + 1) % len(x)
    if bool(x[j]) != bool(x[k]):
        x[j], x[k] = x[k], x[j]
    return tuple(x)


def ring(size, labels=1):
    """All occupations on an even periodic ring. Labels stand for passive tags."""
    if size < 4 or size % 2:
        raise ValueError("Need two disjoint layers on at least four sites")
    words = list(product(range(labels + 1), repeat=size))
    address = {w: i for i, w in enumerate(words)}
    one = np.eye(len(words))
    swaps = [one[:, [address[tie(w, j)] for w in words]] for j in range(size)]
    gates = [(one + 1j * a) / (1 + 1j) for a in swaps]
    layer = [np.linalg.multi_dot(gates[s::2]) for s in (0, 1)]
    charges = []
    for s, sign in enumerate((1, -1)):
        densities = []
        for j in range(s, size, 2):
            a, b = swaps[j], swaps[(j + 1) % size]
            d = 3 * one - a - b - a @ b @ a + sign * 1j * (a @ b - b @ a)
            # Independent sign banks. Rotate just the first bond on this triple.
            t = gates[j] if s == 0 else gates[j].conj().T
            meter = one - a + 2 * t.conj().T @ (one - b) @ t
            np.testing.assert_allclose(meter, d, atol=1e-14)
            densities.append(d)
        charges.append(sum(densities))
    return words, layer, charges


def action(xs, t, s):
    """Apply one charge to the mode at a given infinite-path pattern."""
    occupied = set(xs)
    starts = {x - d for x in xs for d in range(3) if (x - d) % 2 == s}
    result = 0j
    for j in starts:
        triple = tuple(int(y in occupied) for y in range(j, j + 3))
        rest = occupied.difference(range(j, j + 3))

        def term(steps, triple=triple, rest=rest, j=j):
            for step in steps:
                triple = tie(triple, step)
            return amplitude(
                tuple(sorted(rest | {j + d for d, b in enumerate(triple) if b})), t
            )

        result += (
            3 * term(())
            - term((0,))
            - term((1,))
            - term((0, 1, 0))
            + (-1) ** s * 1j * (term((0, 1)) - term((1, 0)))
        )
    return result


def audit_ring(size, labels):
    words, (a, b), (qe, qo) = ring(size, labels)
    u = b @ a
    q = (qe + qo) / 2
    for observable in (qe, qo):
        np.testing.assert_allclose(u.conj().T @ observable @ u, observable, atol=1e-12)
        assert np.linalg.eigvalsh(observable)[0] > -1e-12
    # Same instrument, deliberately reverse the order.
    rev = a @ b
    drift = np.max(abs(rev.conj().T @ q @ rev - q))
    return dict(
        sites=size,
        labels=labels,
        words=len(words),
        all_sectors_conserve=True,
        one_sharp=float(q[1, 1].real),
        reversed_largest_matrix_change=round(float(drift), 10),
    )


def audit_mode(n):
    t = (1 + sqrt(n * n + 1)) / 2
    np.testing.assert_allclose(phases(n, t)[0], -1, atol=1e-13)
    np.testing.assert_allclose(prices(n, t).mean(), 4 / n)
    probes = [tuple(range(n)), tuple(range(1, n + 1)), tuple(range(0, 2 * n, 2))]
    if n <= 3:
        probes = list(combinations(range(-2, 6), n))
    for parameter in (0, 0.5, 1, t):
        for xs in probes:
            for s, q in enumerate(prices(n, parameter)):
                np.testing.assert_allclose(
                    action(xs, parameter, s),
                    q * amplitude(xs, parameter),
                    atol=1e-12,
                    rtol=0,
                )
    return dict(
        n=n,
        path_checks=len(probes) * 8,
        K_pi=dict(
            t=round(t, 12),
            staggered=[round(float(q), 12) for q in prices(n, t)],
            mean=round(4 / n, 12),
            split_floor=round(threshold(n, pi), 12) if n > 1 else None,
        ),
        K_zero_upper=round(float(prices(n, 0.5).mean()), 12),
    )


def report():
    return dict(
        line=[audit_line(n) for n in (2, 4, 6, 8)],
        ring=[audit_ring(n, labels) for n, labels in ((4, 1), (6, 1), (8, 1), (4, 2))],
        modes=[audit_mode(n) for n in (1, 2, 3, 9)],
    )


if __name__ == "__main__":
    Path(__file__).with_name("result.json").write_text(
        json.dumps(report(), indent=2) + "\n"
    )
