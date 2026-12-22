"""Rational root, convexity, volume and skew-line enclosures for a timed shell."""

from fractions import Fraction as Q
from math import isqrt, nextafter, inf

import numpy as np

from shell import FREE, PORT, DIM, jacobian

GRID = 10**12


def enclose_float(value, up):
    return nextafter(float(value), inf if up else -inf)


def endpoints(bounds):
    return [enclose_float(bounds[0], False), enclose_float(bounds[1], True)]


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def mul(x, y):
    values = [a * b for a in x for b in y]
    return (min(values), max(values))


def square(x):
    lo = 0 if x[0] <= 0 <= x[1] else min(a * a for a in x)
    return (lo, max(a * a for a in x))


def div(x, y):
    assert y[0] > 0
    return mul(x, (1 / y[1], 1 / y[0]))


def sqrt_bounds(x):
    def floor_sqrt(a):
        q = Q(a)
        return isqrt(q.numerator * GRID**2 // q.denominator)

    return (Q(floor_sqrt(x[0]), GRID), Q(floor_sqrt(x[1]) + 1, GRID))


def around_distance(bounds):
    return (Q(str(bounds[0])) - Q(1, 10**9), Q(str(bounds[1])) + Q(1, 10**9))


def unfold_range(squares):
    if all(
        squares[e] == (Q(1), Q(1)) for e in [(0, 1), (0, 5), (1, 5), (0, 7), (1, 7)]
    ):
        return (Q(3), Q(3))
    d2 = squares[(0, 1)]
    d = sqrt_bounds(d2)
    chart = []
    for i in (5, 7):
        a, b = squares[(0, i)], squares[(1, i)]
        x = div(add(sub(a, b), d2), mul((2, 2), d))
        chart.append((x, sqrt_bounds(sub(a, square(x)))))
    (x, y), (u, v) = chart
    return add(square(sub(x, u)), square(add(y, v)))


def minus(x, y):
    return [sub(a, b) for a, b in zip(x, y)]


def cross(x, y):
    return [
        sub(mul(x[(i + 1) % 3], y[(i + 2) % 3]), mul(x[(i + 2) % 3], y[(i + 1) % 3]))
        for i in range(3)
    ]


def dot(x, y):
    v = (0, 0)
    for a, b in zip(x, y):
        v = add(v, mul(a, b))
    return v


def normalized_norm(v):
    s = (0, 0)
    for a in v:
        s = add(s, square(a))
    return sqrt_bounds(s)


def rational_grid(a):
    return np.array(
        [int(round(float(z) * GRID)) for z in np.asarray(a).flat], dtype=object
    ).reshape(a.shape)


def certify(vertices, edges, faces, square_ranges, flipped):
    targets = dict(square_ranges)
    if flipped:
        targets[(5, 7)] = unfold_range(square_ranges)
    central = np.array(
        [int(round((targets[e][0] + targets[e][1]) / 2 * GRID**2)) for e in edges],
        dtype=object,
    )
    spread = max(
        max(abs(z - Q(c, GRID**2)) for z in targets[e]) for e, c in zip(edges, central)
    )
    X = rational_grid(vertices)
    u, v = np.array(edges).T
    delta = X[u] - X[v]
    f = np.sum(delta**2, axis=1) - central
    J = np.zeros((len(edges), 12, 3), dtype=object)
    J[np.arange(len(edges)), u] = 2 * delta
    J[np.arange(len(edges)), v] = -2 * delta
    J = J[:, PORT, DIM]
    B = rational_grid(np.linalg.inv(jacobian(vertices[PORT, DIM], edges)))
    base = Q(max(abs(B @ f)), GRID**3)
    norm_b = Q(max(np.sum(abs(B), axis=1)), GRID)
    z = Q(
        max(np.sum(abs(np.eye(len(edges), dtype=object) * GRID**2 - B @ J), axis=1)),
        GRID**2,
    )
    y = base + norm_b * spread
    rad = Q(1, 10**9)
    while rad <= Q(1, 10):
        contraction = z + 24 * norm_b * rad
        if contraction < 1 and y + contraction * rad < rad:
            break
        rad *= 2
    else:
        raise AssertionError(
            f"interval root failed with y={float(y)}, normB={float(norm_b)}"
        )
    rgrid = int(rad * GRID)
    assert rad * GRID == rgrid
    boxes = [
        [
            (
                X[i, j] - (rgrid if (i, j) in FREE else 0),
                X[i, j] + (rgrid if (i, j) in FREE else 0),
            )
            for j in range(3)
        ]
        for i in range(12)
    ]
    vol = (0, 0)
    margins = []
    for i, j, k in faces:
        n = cross(minus(boxes[j], boxes[i]), minus(boxes[k], boxes[i]))
        vol = add(vol, dot(boxes[i], n))
        margins.extend(
            dot(minus(boxes[i], boxes[t]), n)[0]
            for t in range(12)
            if t not in (i, j, k)
        )
    volume = tuple(Q(k, 6 * GRID**3) for k in vol)
    i, j, k, last = (0, 3, 5, 6)
    normal = cross(minus(boxes[j], boxes[i]), minus(boxes[last], boxes[k]))
    dl = dot(minus(boxes[k], boxes[i]), normal)
    dnum = sqrt_bounds(square(dl))
    nlen = normalized_norm(normal)
    skew = div(dnum, nlen)
    skew = tuple(q / GRID for q in skew)
    diameter = (
        normalized_norm(
            [
                (0, max(x[j][1] for x in boxes) - min(x[j][0] for x in boxes))
                for j in range(3)
            ]
        )[1]
        / GRID
    )
    return dict(
        grid=GRID,
        center_numerators=X.tolist(),
        radius=str(rad),
        center_residual_bound=str(base),
        inverse_jacobian_norm=str(norm_b),
        derivative_defect=str(z),
        perturbation_in_squares=str(spread),
        contraction_bound=str(contraction),
        fixed_point_displacement_bound=str(y),
        volume_interval=endpoints(volume),
        all_face_support_margin_lower=enclose_float(Q(min(margins), GRID**3), False),
        diagonal_pair=[i, j, k, last],
        skew_interval=[
            max(0.0, enclose_float(skew[0], False)),
            enclose_float(skew[1], True),
        ],
        diameter_upper=enclose_float(diameter, True),
    )


def face_area_total(faces, sq):
    value = (Q(0), Q(0))
    for a, b, c in faces:
        ab = sq[tuple(sorted((a, b)))]
        bc = sq[tuple(sorted((b, c)))]
        ca = sq[tuple(sorted((c, a)))]
        # 16 A^2 = 2(xy + yz + zx) - (x^2+y^2+z^2)
        products = add(add(mul(ab, bc), mul(bc, ca)), mul(ca, ab))
        powers = add(add(square(ab), square(bc)), square(ca))
        value = add(value, sqrt_bounds(sub(mul((2, 2), products), powers)))
    return endpoints([v / 4 for v in value])
