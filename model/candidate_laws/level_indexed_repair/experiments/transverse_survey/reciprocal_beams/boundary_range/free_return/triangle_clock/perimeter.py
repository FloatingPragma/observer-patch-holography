"""Certify a bound on the triangle perimeter from all closed flight windows."""

from fractions import Fraction as Q
from itertools import combinations


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return (
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    )


def perimeter_cap(windows):
    # Each window says m·lengths ≤ duration. Only maximal nonnegative
    # normals are needed when the right-hand sides have been scaled to one.
    normalized = {
        tuple(Q(v, span) for v in trips): (trips, span)
        for trips, span in windows.items()
        if any(trips)
    }
    normals = []
    for n in sorted(normalized, reverse=True):
        if not any(m[1] >= n[1] and m[2] >= n[2] for m in normals):
            normals.append(n)
    # Use the original visitation order for reproducible tie certificates.
    retained = set(normals)
    normals = [n for n in normalized if n in retained]
    bounds = [normalized[n] for n in normals]
    bounds.extend([((1, -1, -1), 0), ((-1, 1, -1), 0), ((-1, -1, 1), 0)])
    unit = (1, 1, 1)
    # Simultaneously construct primal and dual certificates on three active
    # constraints. Their equal objective proves the bound for every length triple.
    for ids in combinations(range(len(bounds)), 3):
        rows = [bounds[i][0] for i in ids]
        rhs = [bounds[i][1] for i in ids]
        a, b, c = rows
        dual_columns = [cross(b, c), cross(c, a), cross(a, b)]
        determinant = dot(a, dual_columns[0])
        if not determinant:
            continue
        weights = [Q(sum(col), determinant) for col in dual_columns]
        if min(weights) < 0:
            continue
        sides = tuple(
            Q(sum(rhs[k] * dual_columns[k][i] for k in range(3)), determinant)
            for i in range(3)
        )
        if not all(dot(m, sides) <= span for m, span in bounds):
            continue
        assert min(sides) >= 0
        assert (
            tuple(sum(weights[i] * rows[i][j] for i in range(3)) for j in range(3))
            == unit
        )
        assert sum(sides) == dot(weights, rhs)
        return dict(
            limit=str(sum(sides)),
            inequalities=[[list(m), span] for m, span in bounds if span],
            attainedSides=list(map(str, sides)),
            active=[
                dict(traversals=rows[i], creditBound=rhs[i], weight=str(weights[i]))
                for i in range(3)
            ],
        )
    raise ValueError("No bounded perimeter certificate")


def class_floor(perimeters):
    # Area ≤ P²/(12√3). At t=1/2, η times odd-minus-even mean
    # area must equal ln(3)/2 if the same physical face closes the chain.
    assert len(perimeters) == 8
    return 6 / (sum(v * v for v in perimeters) / len(perimeters))
