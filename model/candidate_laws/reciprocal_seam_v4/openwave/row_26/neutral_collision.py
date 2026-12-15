"""Two launch copies on six neutral homes. Compare exchange signs before release."""

from itertools import combinations_with_replacement, permutations
import json
from math import acosh, sqrt
from pathlib import Path

import numpy as np

from .response_ranges import ARMS

OUT = Path(__file__).with_suffix(".json")
A, B = (0, 2, 3), (1, 4, 5)
CYCLE = ((0, 1), (1, 2), (2, 0))
PERMS = tuple(permutations(range(3)))


def single(rho):
    """Three odd rates and the ordered sign on a separate copy."""
    swaps = []
    for j, k in CYCLE:
        perm = np.eye(3)
        perm[[j, k]] = perm[[k, j]]
        swaps.append(perm)
    odd = [(1 - np.trace(rho @ s).real) / 2 for s in swaps]
    y = np.trace(rho @ swaps[0] @ swaps[1]).imag
    return np.array([*odd, y])


def modes(readings):
    a, b, c, y = readings
    return np.array([a, (2 * (b + c) - a) / 3, (c - b) / sqrt(3), y / sqrt(3)])


def parity(perm):
    return (-1) ** sum(i > j for k, i in enumerate(perm) for j in perm[k + 1 :])


def sign_effects():
    """Compress products of physical swaps only *after* exchanging all chosen pairs."""
    words = [(1 << a) | (1 << b) for a in A for b in B]
    effects = []
    for perm in PERMS:
        rows = []
        for links in (*CYCLE, (0, 1, 2)):
            moved = np.array(words)
            for j in links:
                a, b = A[j], B[perm[j]]
                different = ((moved >> a) ^ (moved >> b)) & 1
                moved ^= (different << a) | (different << b)
            # A final outcome with both vacancies on the same bank has no
            # overlap with the input. The detector still counts every outcome.
            rows.append(moved[:, None] == np.array(words)[None, :])
        effects.append(rows)
    return np.array(effects)


BANK = sign_effects()
SIGNS = np.array([parity(p) for p in PERMS])


def collision(rho, tau):
    """Three products of two signs, followed by the product of all three."""
    return np.einsum("ab,pjab->pj", np.kron(rho, tau), BANK).real


def imaginary_product(scores):
    return SIGNS @ scores[:, :3].sum(axis=1) / 6


def distances(x, y, j, dx, dy):
    """Use the two-copy imaginary product, not the ordered comparison."""
    a, b, r, _ = x
    c, d, s, _ = y
    if min(a, b, c, d, dx, dy) <= 0:
        raise ValueError("Positive determinants and both references required")
    cross = a * d + b * c - 2 * r * s - j
    scale = 2 * sqrt(dx * dy)
    if cross < scale - 1e-12:
        raise ValueError("Inconsistent signs")
    num = 0 if abs(cross - scale) < 1e-14 else cross - scale
    return [num / (b * d), acosh(1 + num / scale), num / (a * c)]


def report():
    meta = json.loads(OUT.with_name("member_duration.json").read_bytes())
    assert meta["group"] == 4077605815
    singles = {label: single(r) for label, r in ARMS.items()}
    parts = {label: modes(x) for label, x in singles.items()}
    products = {}
    scores = {}
    det = {}
    for i, j in combinations_with_replacement(ARMS, 2):
        raw = collision(ARMS[i], ARMS[j])
        h = imaginary_product(raw)
        products[i, j] = h
        if i == j:
            a, b, r, _ = parts[i]
            det[i] = a * b - r * r - h / 2
        scores[i + "_" + j] = dict(
            two_sign_sum=raw[:, :3].sum(axis=1).round(12).tolist(),
            three_signs=raw[:, 3].round(12).tolist(),
            imaginary_product=round(float(h), 12),
        )
    pairs = {}
    for (i, j), h in products.items():
        if i != j:
            pairs[i + "_" + j] = np.round(
                distances(parts[i], parts[j], h, det[i], det[j]), 10
            ).tolist()
    return dict(
        group=meta["group"],
        manifest_sha256=meta["manifest_sha256"],
        homes=meta["homes"],
        registers=[list(A), list(B)],
        permutations=list(map(list, PERMS)),
        single={k: r.round(12).tolist() for k, r in singles.items()},
        collisions=scores,
        distances=pairs,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
