"""Finite exact controls for the joint thermal table and its bandwidth test."""

from fractions import Fraction as Q
from itertools import product


def hard(q, probes=1):
    # Signed residues of possible cycles. The largest selected power wins.
    edges = q * probes
    n, N = q + 1, 2 ** (edges + 1)
    nodes = [2**j for j in range(edges)]
    assert sum(nodes) < N // 2 and all(sum(nodes[:i]) < v for i, v in enumerate(nodes))
    if edges <= 9:
        assert all(
            sum(v * s for v, s in zip(nodes, signs, strict=True)) % N
            for signs in product((-1, 0, 1), repeat=edges)
            if any(signs)
        )
    D = (N // 2) ** (q - 1)
    delta = Q(1, 16 * edges * n * D * N)
    eps = (delta / 4) ** (2 * q) / (16 * q * D)
    cap = eps * (4 / delta) ** (2 * q)
    assert edges * delta < Q(6, N)
    assert D * (eps + (q - 1) * delta + cap) < Q(1, q)
    # A q-edge forest cannot fit into q vertices.
    assert n > q and 2 * eps < 1


def kernel():
    # For [[1,i],[-i,1]], the unit null direction is (-i,1)/sqrt(2).
    # At phase i and Boltzmann ratio b, the normalized two-level model
    # has off-diagonal i*(1-b)/(1+b). Its span bound is exactly tight.
    for turns in (0, 1, 4, 40):
        b = Q(1, 2 ** (1 + 4 * turns))
        contrast = (1 - b) / (1 + b)
        error = 1 - contrast
        assert error > 0 and (2 - error) / error == 1 / b
        assert abs(1 - contrast) == 2 * b / (1 + b)
        # The same grid, including phase i, is attainable with a positive
        # definite table. Every such choice has nonzero reverse mass.
        assert 1 - contrast**2 > 0


def cross():
    # Eigenangle unit pi/2, beta*hbar*pi/(2*Delta)=log 2. Two channels.
    # Specify excited columns by a real squared scale times a unit power
    # of i in each channel. The self-inverse phase has real signs (1,-1).
    target = [(1, Q(1), (0, 1)), (3, Q(2), (0, 3)), (2, Q(1), (0, 2))]

    def gram(rows):
        out = {}
        for j, k, a, c in product(range(4), range(4), range(2), range(2)):
            re = im = Q(0)
            for index, mass, ray in rows:
                phase = (index * (k - j) + ray[c] - ray[a]) % 4
                re += mass * (1, 0, -1, 0)[phase]
                im += mass * (0, 1, 0, -1)[phase]
            out[j, a, k, c] = re, im
        return out

    wanted = gram(target)
    assert wanted[0, 0, 0, 1] == (-1, -1)
    assert all(
        wanted[j, a, k, b] == wanted[0, a, (k - j) % 4, b] for j, a, k, b in wanted
    )
    # The three temporal Fourier columns are orthogonal. Conjugation
    # exchanges the first two directions and preserves the third.
    for L in (1, 4, 15):
        b = {i: Q(1, 2 ** (4 * L + i)) for i in (1, 2, 3)}
        g = 1 / (1 + sum(b.values()))
        assert g > 1 - Q(3, 2 ** (4 * L))
        up = {
            1: (1 - 2 * b[3]) / (1 - b[1] * b[3]),
            3: (2 - b[1]) / (1 - b[1] * b[3]),
            2: 1 / (1 + b[2]),
        }
        rows = []
        for i, _, ray in target:
            # Squared column scale for the Hermitian ground coupling.
            norm = up[i] / g
            assert norm > 0
            rows.extend(
                [(i, g * norm, ray), (-i, g * b[i] * norm, tuple(-v for v in ray))]
            )
        assert gram(rows) == wanted
        # Replacing conjugation by a transpose-free copy spoils a cross term.
        bad = [(i, w, tuple(-v for v in ray) if i < 0 else ray) for i, w, ray in rows]
        assert gram(bad) != wanted


def check():
    for q in (*range(1, 15), 38):
        hard(q)
    for q, probes in ((1, 256), (2, 4), (3, 3), (7, 5)):
        hard(q, probes)
    kernel()
    cross()
    print("Complex phases, reverse cross terms, bandwidth and forest controls passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
