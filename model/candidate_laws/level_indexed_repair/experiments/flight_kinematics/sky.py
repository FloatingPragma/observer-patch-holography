"""A local receiver for four persistent sky directions in a flat comparison spacetime."""

from itertools import combinations
from decimal import Decimal as D, getcontext

getcontext().prec = 90
ONE = [D(1)] * 4


def sqrt(value):
    return D(value).sqrt()


def linear_solve(matrix, vector):
    """Four measured covectors. Partial pivoting also diagnoses a deficient sky."""
    rows = [[D(matrix[i, j]) for j in range(4)] + [D(vector[i])] for i in range(4)]
    for column in range(4):
        pivot = max(range(column, 4), key=lambda i: abs(rows[i][column]))
        if rows[pivot][column] == 0:
            raise ValueError("The four references do not span spacetime")
        rows[column], rows[pivot] = rows[pivot], rows[column]
        divisor = rows[column][column]
        rows[column] = [x / divisor for x in rows[column]]
        for i in range(4):
            if i != column:
                factor = rows[i][column]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[column])]
    return [row[-1] for row in rows]


def inner(u, v):
    return dot(u, v[0:1] + [-x for x in v[1:]])


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def regular_sky():
    k = sqrt(3)
    return [
        [D(1), x / k, y / k, z / k]
        for x, y, z in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    ]


def observe(velocity, beams):
    """Boost each actual incoming wavevector to this rest frame before reading its bearing."""
    t, p = velocity[0], velocity[1:]
    assert near(inner(velocity, velocity), 1)
    directions = []
    frequencies = []
    for k in beams:
        n = k[1:]
        pn = dot(p, n)
        omega = t * k[0] - pn
        direction = [(x + y * (pn / (1 + t) - k[0])) / omega for x, y in zip(n, p)]
        assert omega > 0 and near(dot(direction, direction), 1)
        frequencies.append(omega)
        directions.append(direction)
    # Supply only measured angles and relative colours. Independent units at each appointment.
    G = {(i, i): D(0) for i in range(4)}
    for i, j in combinations(range(4), 2):
        G[i, j] = G[j, i] = 1 - dot(directions[i], directions[j])
    return G, [f / frequencies[0] for f in frequencies]


def solve_sky(first, second):
    G, Z = first, second
    Q = {(i, j): G[i, j] / Z[i, j] for i, j in combinations(range(4), 2)}
    # Three pairwise angular changes determine the first positive Doppler scale.
    first_scale = sqrt(Q[0, 1] * Q[0, 2] / Q[1, 2])
    ratios = [first_scale, *[Q[0, i] / first_scale for i in (1, 2, 3)]]
    if not all(near(ratios[i] * ratios[j], q) for (i, j), q in Q.items()):
        return None
    coeff = linear_solve(G, ratios)
    if not near(dot(ratios, coeff), 1):
        return None
    return dot(ONE, coeff)


def solve_colours(sky, z):
    coeff = linear_solve(sky, z)
    square = dot(z, coeff)
    if square <= 0:
        return None
    return dot(ONE, coeff) / sqrt(square)


def near(x, y):
    return abs(x - y) <= D("1e-46") * max(1, abs(x), abs(y))


def show(x):
    return format(x, ".13g")


def controls():
    beams = regular_sky()
    rest = [D(1), 0, 0, 0]
    moving = [D(21), 0, 0, sqrt(440)]
    a, w = observe(rest, beams)
    b, v = observe(moving, beams)
    ratios = [r / s for r, s in zip(v, w)]
    assert near(solve_sky(a, b), 21) and near(solve_sky(b, a), 21)
    assert near(solve_colours(a, [19 * x for x in ratios]), 21)
    assert near(solve_sky(a, a), 1) and near(solve_colours(a, [7] * 4), 1)
    # Change colour independently. The same angle-only reading survives while the
    # colour procedure can produce a physically plausible but incorrect velocity.
    mono = [1 / x for x in ratios]
    drifted = [[e * factor for e in ray] for ray, factor in zip(beams, mono)]
    b2, v2 = observe(moving, drifted)
    assert near(solve_sky(a, b2), 21) and near(
        solve_colours(a, [q / p for q, p in zip(v2, w)]), 1
    )
    altered = beams[:3] + [[D(1), D(0), D(1), D(0)]]
    b3, _ = observe(moving, altered)
    assert solve_sky(a, b3) is None
    # A physically moved reference can imitate the receiver motion. Apply the
    # same boost to all four source wavevectors while keeping the receiver at rest.
    same_late = [
        [21 * k[0] - moving[3] * k[3], k[1], k[2], 21 * k[3] - moving[3] * k[0]]
        for k in beams
    ]
    sham, sham_colours = observe(rest, same_late)
    assert all(near(sham[i, j], b[i, j]) for i, j in combinations(range(4), 2))
    assert all(near(x, y) for x, y in zip(sham_colours, v))
    assert near(solve_sky(a, sham), 21)
    # A reduced receiver reads only three relative colours and the INITIAL bearings.
    # Three distinct null sources on this direction cone all give ratio one in both frames.
    cz = sqrt(D(10) / 11)
    sz = sqrt(1 - cz**2)
    cone = [
        [D(1), sz, 0, cz],
        [D(1), -sz / 2, sz * sqrt(3) / 2, cz],
        [D(1), -sz / 2, -sz * sqrt(3) / 2, cz],
    ]
    assert all(near(inner(moving, k), inner(rest, k)) for k in cone)
    return dict(
        actualGamma="21",
        angleGamma=show(solve_sky(a, b)),
        rescaledColourGamma=show(solve_colours(a, [19 * x for x in ratios])),
        independentEmitterDriftAngleGamma=show(solve_sky(a, b2)),
        independentEmitterDriftColourGamma=show(
            solve_colours(a, [q / p for q, p in zip(v2, w)])
        ),
        changedOneBearingRejected=True,
        coherentlyRedirectedSkyOnStationaryReceiverApparentGamma=show(
            solve_sky(a, sham)
        ),
        threeInitialBearingsAndUnchangedColoursPermitGamma=[1, 21],
        identicalSkiesGamma="1",
    )
