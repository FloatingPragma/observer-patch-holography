"""Fit two inside views from two-way return records and five shared events."""

import json

from sympy import Matrix, diag, eye, sqrt
from sympy import Rational as Q

FORM = diag(-1, 1, 1, 1, 1)
TURN = Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])


def norm(v):
    return sqrt(v.dot(v))


def launch(bearing, early, late):
    """Inputs are a unit bearing and exp(clock reading / L) at emission and return."""
    if early <= 0 or late <= early or bearing.dot(bearing) != 1:
        raise ValueError("need a resolved outward direction and ordered positive marks")
    x = (late - early) / (early + late)
    u = 2 * early * late / (early + late)
    v = 2 / (early + late)
    return Matrix([(u - v) / 2, *(x * bearing), (u + v) / 2]).applyfunc(
        lambda z: z.simplify()
    )


def receive(event):
    r = event[1:4, 0]
    x = norm(r)
    u = event[0] + event[4]
    if (event.T * FORM * event)[0] != 1 or u <= 0 or not 0 < x < 1:
        raise ValueError("outside the common visible patch or at its origin")
    return r / x, u / (1 + x), u / (1 - x)


def compare(left, right):
    """No worldline, axis correspondence, displacement or origin supplied."""
    if len(left) != 5 or len(right) != 5:
        raise ValueError("need five shared events")
    p, q = [Matrix.hstack(*(launch(*row) for row in data)) for data in (left, right)]
    if p.det() == 0:
        raise ValueError("need independent events")
    if p.T * FORM * p != q.T * FORM * q:
        raise ValueError("incompatible event intervals")
    frame = q * p.inv()
    if frame[0, 0] < 1:
        raise ValueError("opposite time orientations")
    return frame


def control():
    # Supplied unit de Sitter chart. Neither observer sees the other clock origin,
    # the coordinates of the comoving reflectors or their axis correspondence.
    a, b = Q(3, 10), Q(2, 5)
    q = [
        Matrix(v)
        for v in [
            (0, b, 0),
            (0, -b, 0),
            (0, 0, b),
            (a, 0, b),
            (a, b, 0),
            (a, 0, -b),
            (a / 2, b / 2, 0),
            (a / 2, 0, -b / 2),
        ]
    ]
    rates = [Q(1), Q(6, 5), Q(8, 5)]
    samples = [
        (r, q[i])
        for i, r in enumerate([rates[0], rates[1], rates[0], rates[0], rates[2]])
    ]
    samples.extend((r, p) for p in q[5:] for r in rates)

    def reports(center, rotation, zero):
        out = []
        for scale, p in samples:
            v = p - center
            d = norm(v)
            amp = d * scale
            assert 0 < amp < 1
            out.append(
                (rotation * v / d, zero * scale / (1 + amp), zero * scale / (1 - amp))
            )
        return out

    return [
        reports(Matrix([0, 0, 0]), eye(3), 1),
        reports(Matrix([a, 0, 0]), TURN, Q(5, 4)),
        reports(Matrix([a / 2, 0, 0]), TURN**2, Q(3, 4)),
    ]


def make():
    sets = control()
    frames = {}
    count = 0
    for i, source in enumerate(sets):
        for j, target in enumerate(sets):
            if i == j:
                continue
            f = compare(source[:5], target[:5])
            assert f.T * FORM * f == FORM
            frames[i, j] = f
            for a, b in zip(source[5:], target[5:], strict=True):
                assert receive(f * launch(*a)) == b
                count += 1
    assert frames[1, 2] * frames[0, 1] == frames[0, 2]
    # Reconstruct distances on agreed flat slices chosen by the comoving family.
    scales = []
    for k in range(3):
        x, y, z = (launch(*sets[0][j + k]) for j in (5, 8, 11))
        u = x[0] + x[4]
        assert y[0] + y[4] == z[0] + z[4] == u
        scales.append((u, norm(x[1:4, 0] - y[1:4, 0]), norm(x[1:4, 0] - z[1:4, 0])))
    assert all(
        b / a == scales[0][1] / scales[0][0] and c / a == scales[0][2] / scales[0][0]
        for a, b, c in scales
    )
    return {
        "scope": "2b. Exact supplied de Sitter controls in units of L. Three receivers, each with its own origin and axes. Independent of the Level 202 archive.",
        "registration_events": 5,
        "held_events": 9,
        "ordered_pairs": len(frames),
        "held_bearing_and_clock_predictions": count,
        "triple_composition": True,
        "outer_times_in_exp_units": [str(a) for a, _, _ in scales],
        "distance_ratios": [str(v / scales[0][1]) for _, v, _ in scales],
        "first_transform": [list(map(str, r)) for r in frames[0, 1].tolist()],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
