"""Exact twelve-port calibration and classical controls for one weak analyzer."""

from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "ports.py").is_file())
REP = run_path(str(LAW / "openwave/baryon_binding/singlet/representation/check.py"))


def signature(matrix):
    return tuple(matrix.ravel())


def check():
    ports = REP["ports"]
    spatial, colour, even, central = REP["blocks"]()
    REP["command_sectors"](spatial, colour, even, central, REP["command_factory"]())
    lookup = {tuple(v): i for i, v in enumerate(spatial[:12])}
    ident = np.eye(3, dtype=int)
    group = []
    for j, signs in product(range(3), product((-1, 1), repeat=3)):
        if np.prod(signs) != 1:
            continue
        g = np.roll(ident, j, axis=0) @ np.diag(signs)
        perm = [lookup[tuple(g @ v)] for v in spatial[:12]]
        indices = np.ix_([*perm, 12], [*perm, 12])
        for i, v in enumerate(perm):
            for coeff in (ports.A, ports.B):
                assert np.array_equal(coeff[v][indices], coeff[i])
        group.append(g)
    rotations = {signature(g) for g in group}
    assert len(rotations) == 12 and all(
        signature(a @ b) in rotations for a, b in product(group, repeat=2)
    )
    # Checking all nine basis matrices covers arbitrary prepared/analyzed directions.
    for i, j in product(range(3), repeat=2):
        unit = np.zeros((3, 3), dtype=int)
        unit[i, j] = 1
        assert np.array_equal(
            sum(g @ unit @ g.T for g in group), 4 * int(i == j) * ident
        )
    half = [g for g in group if np.trace(g) == -1]
    assert len(half) == 3 and np.array_equal(sum(half), -ident)
    cycle = np.roll(ident, 1, axis=0)
    assert signature(cycle) in rotations and np.trace(cycle) == 0

    # A sharp classical reading on the four tetrahedral vertices has the same means.
    vertices = [v for v in product((-1, 1), repeat=3) if np.prod(v) == 1]
    start = vertices[0]
    controls = [
        Fraction(sum(tuple(g @ h @ g.T @ start) == start for g in group), 12)
        for h in (ident, half[0], cycle)
    ]
    assert controls == [1, 0, Fraction(1, 4)]
    # No action on three sharp labels admits a nontrivial Klein four
    # together with the properly cycling axis turn.
    labels = tuple(range(3))
    perms = list(permutations(labels))

    def compose(x, y):
        return tuple(x[i] for i in y)

    homs = 0
    for x, y, c in product(perms, repeat=3):
        z = compose(x, y)
        if compose(x, x) != labels or compose(y, y) != labels or z != compose(y, x):
            continue
        if compose(c, compose(c, c)) != labels:
            continue
        if compose(c, x) != compose(y, c) or compose(c, y) != compose(z, c):
            continue
        assert x == y == z == labels
        homs += 1
    assert homs == 3
    print(
        "12 proper rotations of the installed weak command space. All nine matrix identities hold."
    )
    print(
        "Three-state permutation control: all half-turns invisible. Four-state control: 1, 0, 1/4."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
