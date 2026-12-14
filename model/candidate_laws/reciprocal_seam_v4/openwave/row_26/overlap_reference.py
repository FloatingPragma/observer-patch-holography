"""Compatible triple colour references at every undisturbed count on five holders."""

from hashlib import sha256
from itertools import combinations, permutations
import json
from math import factorial, sqrt
from pathlib import Path

import numpy as np

from . import patch_charge as patch

OUT = Path(__file__).with_suffix(".json")
PATH = (12, 16, 0, 4, 8)
PRIORITIES = (6, 25, 24, 27)


def mean_plane():
    """Exact finite sum for the mean of (I - |v><v|)^⊗5 over unit rays in C³."""
    indices = np.arange(243).reshape((3,) * 5)
    total = np.zeros((243, 243), np.int64)
    for k in range(6):
        coefficient = (-1) ** k * (factorial(7) // factorial(k + 2))
        for sites in combinations(range(5), k):
            for order in permutations(sites):
                axes = list(range(5))
                for i, j in zip(sites, order, strict=True):
                    axes[i] = j
                total[indices.ravel(), indices.transpose(axes).ravel()] += coefficient
    return total / (factorial(7) // 2)


def swaps(d):
    def swap(i, j):
        idx = np.arange(d**5).reshape((d,) * 5)
        return np.eye(d**5)[idx.swapaxes(i, j).ravel()]

    return swap


def coefficients():
    _, (s, low, high) = patch.prepare()
    real = (low - high) / sqrt(7)
    alpha = s / 4 - real
    beta = real + 1j * (low + high - 4 * alpha) / 3
    return alpha, beta


def model(d=3):
    """d=2 before the common plane average, d=3 after. Return states and A,B."""
    swap = swaps(d)
    ident = np.eye(d**5)
    odd = [(ident - swap(i, i + 1)) / 2 for i in range(4)]
    gate = [ident - (1 + 1j) * q for q in odd]
    a, b = gate[0] @ gate[2], gate[1] @ gate[3]
    alpha, beta = coefficients()

    def hermitian(z):
        return (z + z.conj().T) / 2

    gamma = beta / (1.5 - 0.5j) ** 2
    ref = alpha / 4 * ident + hermitian(gamma * (b @ a))
    # Two disjoint odd pairs averaged over the positions. Five choices of
    # spectator and three matchings of the other four.
    pairs = np.zeros_like(ident)
    for sites in combinations(range(5), 4):
        i, *rest = sites
        for j in rest:
            k, last = [x for x in rest if x != j]
            pairs += (ident - swap(i, j)) @ (ident - swap(k, last)) / (8 * 15)
    uniform = (8 * ident / 32 + 5 * pairs) / 13
    # Same three initial marginals but no requirement of stationarity.
    p = patch.SPECTRUM @ patch.prepare()[1]
    other = 3 * alpha / 4 * ident
    for j in range(3):
        x, y = (j, j + 1) if j != 1 else (2, 1)
        other = other + hermitian(beta * (gate[y] @ gate[x])) / 4
    for j in (1, 2):
        other -= (p * odd[j] + (1 - p) * (ident - odd[j]) / 3) / 8
    plane = mean_plane() if d == 3 else ident
    return (plane @ ref, plane @ uniform, plane @ other), (a, b)


def region(rho, start, length):
    sizes = (3**start, 3**length, 3 ** (5 - start - length))
    return np.einsum("ijkilk->jl", rho.reshape(sizes * 2))


def read():
    raw = patch.OUT.read_bytes()
    data = json.loads(raw)
    assert data["source"] == patch.a.check_chart()
    (reference, uniform, other), layers = model()
    rows = {}
    for name, rho in (
        ("reference", reference),
        ("one_percent", 0.99 * reference + 0.01 * uniform),
        ("uniform", uniform),
        ("same_triples", other),
    ):
        odds = []
        for g in (*layers, None):
            odds.append(
                [patch.a.mean(region(rho, i, 2), patch.a.ODD) for i in range(4)]
            )
            if g is not None:
                rho = g @ rho @ g.conj().T
        rows[name] = np.rint(1e10 * np.array(odds)).astype(int).tolist()
    return dict(
        source=data["source"],
        patch_charge_sha256=sha256(raw).hexdigest(),
        holders=list(PATH),
        priorities=list(PRIORITIES),
        counts=[0, 1, 2],
        unit=10**10,
        odd=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
