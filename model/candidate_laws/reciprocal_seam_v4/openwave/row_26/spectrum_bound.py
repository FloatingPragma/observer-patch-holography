"""Exact upper count for the folded tracial response. See spectrum_bound.md."""

from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
import json
from math import comb
from pathlib import Path

import numpy as np
from sympy import Poly, Symbol, ZZ

OUT = Path(__file__).with_suffix(".json")
SHAPES = ("6", "51", "42", "411", "33", "321", "222")
X = Symbol("X")
D = 32  # multiply every sweep by 2^5


def word_traces(shape, limit):
    """Traces of (32 F)^k in the two reflection sectors, Gaussian integers."""
    pop = list(map(int, shape))
    words = [
        w
        for w in product(range(len(pop)), repeat=6)
        if [w.count(j) for j in range(len(pop))] == pop
    ]
    loc = {w: i for i, w in enumerate(words)}
    reverse = [loc[w[::-1]] for w in words]
    swaps = [
        [loc[w[:j] + w[j : j + 2][::-1] + w[j + 2 :]] for w in words]
        for j in (1, 3, 0, 2, 4)
    ]
    real = np.eye(len(words), dtype=object)
    imag = np.zeros_like(real)
    out = np.empty((2, limit + 1, 2), dtype=object)
    for k in range(limit + 1):
        for i, a in enumerate((real, imag)):
            full, rev = a.trace(), a[reverse].trace()
            assert isinstance(full, int) and (full + rev) % 2 == 0
            out[:, k, i] = (full + rev) // 2, (full - rev) // 2
        for swap in swaps:
            # Twice one turn is (1-i) I + (1+i) S.
            p, q = real + imag, imag - real
            real, imag = p - q[swap], q + p[swap]
    return out


def specht_traces(shape, words):
    """Alternating extraction of a Specht character from fixed-content traces."""
    rows = [*map(int, shape), 0, 0][:3]
    result = np.zeros_like(words["6"])
    for p in permutations(range(3)):
        counts = sorted((rows[i] - i + p[i] for i in range(3)), reverse=True)
        if min(counts) >= 0:
            inversions = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
            key = "".join(str(v) for v in counts if v)
            result += (-1) ** inversions * words[key]
    return result


def difference_polynomial(a, b):
    """Roots D²(λ/μ + μ/λ), one per ordered pair from two unitary blocks."""
    size = a[0, 0] * b[0, 0]
    assert size < len(a)
    # Re Tr[(D F_a)^r] conjugate(Tr[(D F_b)^r]).
    joint = (a * b).sum(axis=1)
    powers = [size]
    coefficients = [1]
    for n in range(1, size + 1):
        value = 0
        for j in range(n + 1):
            r = abs(n - 2 * j)
            value += comb(n, j) * (D * D) ** (n - r) * joint[r]
        powers.append(value)
        num = -sum(coefficients[j] * powers[n - j] for j in range(n))
        assert num % n == 0
        coefficients.append(num // n)
    return Poly.from_list(coefficients, X, domain=ZZ)


def restriction(shape):
    rows = [*map(int, shape), 0]
    return {
        tuple(n - (j == i) for j, n in enumerate(rows[:-1]) if n > (j == i))
        for i in range(len(shape))
        if rows[i] > rows[i + 1]
    }


def upper():
    words = {k: word_traces(k, 64) for k in SHAPES}
    traces = {k: specht_traces(k, words) for k in SHAPES}
    dims = {k: v[:, 0, 0].tolist() for k, v in traces.items()}
    # Always include the static term. The hook reductions use the already
    # counted 6↔51 and 51↔51 gaps. Rectangular self pairs only give 1.
    bound = Poly(X - 2 * D * D, X, domain=ZZ)
    increments = {}
    for a, b in combinations_with_replacement(SHAPES, 2):
        if not (restriction(a) & restriction(b)):
            continue
        if a == b and len(set(a)) == 1:
            continue
        if (a, b) in (("51", "411"), ("411", "411")):
            continue
        row = []
        for parity in range(2):
            start = bound.degree()
            p = difference_polynomial(traces[a][parity], traces[b][parity])
            bound = bound.lcm(p.sqf_part())
            row.append(bound.degree() - start)
        increments[f"{a}-{b}"] = row
    return dims, increments, bound


def read():
    dims, increments, p = upper()
    assert p.eval(2 * D**2) == 0 and p.eval(-2 * D**2) != 0
    payload = ",".join(map(str, p.all_coeffs())).encode("ascii")
    return dict(
        parity_dimensions=dims,
        extra_roots=increments,
        cosine_multiplier=2 * D**2,
        degree=p.degree(),
        coefficients_sha256=sha256(payload).hexdigest(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
