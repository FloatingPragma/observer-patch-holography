"""Exact first-order material response in a common colour and weak frame."""

from functools import cache
from itertools import combinations

import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames


def check(ok, message):
    if not ok:
        raise ValueError(message)


@cache
def frames():
    n, m = oriented_cell_frames()
    return tuple(x / sp.sqrt(sp.expand(x[:, 0].dot(x[:, 0]))) for x in (n, m))


@cache
def canonical(t):
    return sp.expand(sp.radsimp(sp.expand(t)))


def inverse_certificate():
    """G_ij = tr(H_i H_j) from the circular and Pauli projector overlaps."""
    n, m = frames()
    a, b = ((x.T * x).applyfunc(canonical) for x in (n, m))
    ones = sp.ones(12, 1)
    for g in (a, b):
        check(g.diagonal() == ones.T, "unit vectors")
    g = (
        (a + sp.ones(12)).applyfunc(lambda t: t**2 / 4) + (b + sp.ones(12)) / 2
    ).applyfunc(sp.expand)
    check(g.det() != 0 and g * ones == 10 * ones, "response basis")
    check(
        ((g - 2 * sp.eye(12)) * m.T).applyfunc(sp.expand).is_zero_matrix,
        "weak directions",
    )
    check((m * ones).applyfunc(sp.expand).is_zero_matrix, "mean")
    check((m * m.T).applyfunc(canonical) == 4 * sp.eye(3), "moment")
    return b


def weights(axis):
    return sp.ones(12, 1) / 12 - frames()[1].T * axis / 4


@cache
def solve(entries):
    # The same triple Gram matrix occurs on multiple labelled ports.
    g = sp.Matrix(3, 3, entries)
    if not g.det():
        return None
    return (g.inv() * sp.ones(3, 1)).applyfunc(canonical)


def vertices(b):
    """For each active triple solve for 3a in the basis of the three weak axes."""
    for triple in combinations(range(12), 3):
        c = solve(tuple(b.extract(triple, triple)))
        if c is None:
            continue
        products = (b[:, list(triple)] * c).applyfunc(sp.expand)
        if all(t <= 1 for t in products):
            check(
                [i for i, t in enumerate(products) if t == 1] == list(triple),
                "active set",
            )
            yield triple, sp.expand(sum(c) / 9)


def certificate():
    b = inverse_certificate()
    feasible = dict(vertices(b))
    bound = (5 - 2 * sp.sqrt(5)) / 3
    check(len(feasible) == 20 and set(feasible.values()) == {bound}, "all directions")
    z = frames()[1].row(2)
    check(min(z) == -max(z), "axis reversal")
    z_bound = canonical(1 / (9 * max(z) ** 2))
    check(z_bound == (5 - sp.sqrt(5)) / 18, "z axis")
    for s in (1, 0, -1):
        w = weights(sp.Matrix([0, 0, s]))
        check(sum(bool(v < 0) for v in w) == 4 * abs(s), "control signs")
    return feasible, bound, z_bound


if __name__ == "__main__":
    extreme, all_sq, fixed_sq = certificate()
    print("Vertices", len(extreme))
    for name, value in [("any axis", all_sq), ("z axis", fixed_sq)]:
        print(name, "max squared length", value, "max length", float(sp.sqrt(value)))
