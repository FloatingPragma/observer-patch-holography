"""Five polynomial rows and the determinant obstruction, independent of electric.py."""

from fractions import Fraction as F
from itertools import product
from math import comb

import sympy as sp

SECTORS = tuple(product(range(4), range(3)))


def columns(i, j, x):
    q = i * x - j
    c, w = comb(3, i), comb(2, j)
    dim = c * w
    return (
        w * ((i == 1) - (i == 2)),
        w * q * int(i in (1, 2)),
        c * q * int(j == 1),
        dim * q,
        dim * q**3,
        c * (j == 1),
    )


def defect(i, j):
    return {(0, 1): 1, (0, 2): 1, (2, 0): 3, (2, 1): 3, (3, 0): 1, (3, 2): -1}.get(
        (i, j), 0
    )


def certify():
    x = sp.Symbol("x")
    for i, j in SECTORS:
        colour, mixed, weak, gravity, cube, _ = columns(i, j, x)
        rhs = (
            -6 * x * (x - 2) * (x - 1) * colour
            - 18 * x**2 * mixed
            - 6 * weak
            + (9 * x**2 - 6 * x + 4) * gravity
            + 6 * x * (3 * x - 2) * defect(i, j)
        )
        assert sp.expand(cube - rhs) == 0
    # The odd-only family works for every rational y=3x in (3/2,3).
    y = sp.Symbol("y")
    generic = {
        "01": 2 * y - 3,
        "10": 3 - y,
        "12": y - 1,
        "21": 1,
        "30": 3 - y,
        "32": y + 3,
    }
    traces = totals(generic, y / 3)
    assert all(sp.expand(z) == 0 for z in traces[:5])
    assert sp.expand(traces[5] - 2 * y) == 0


def totals(m, x):
    return [
        sum(m.get(f"{i}{j}", 0) * columns(i, j, x)[k] for i, j in SECTORS)
        for k in range(6)
    ]


def capacity(i, j):
    # Compressed exterior representative. Choose i colour slots and
    # another slot for either weak load. Return internal multiplicity,
    # not the number of charge or colour entries in a multiplet.
    return comb(4, i) * (4 - i if j else 1)


def evaluate(m):
    assert m.get("01", 0) > 0 and all(type(v) is int and v >= 0 for v in m.values())
    y0 = totals(m, F(0))[2]
    slope = totals(m, F(1))[2] - y0
    assert y0 < 0 and slope > 0
    x = -y0 / slope
    a = totals(m, x)
    assert all(v == 0 for v in a[:5])
    actual = sum(m.get(f"{i}{j}", 0) * defect(i, j) for i, j in SECTORS)
    assert (3 * x - 2) * actual == 0
    return dict(
        copies=m,
        central_x=str(x),
        colour_if_upper_neutral=str(x / 2),
        count_difference=actual,
        anomaly_traces=list(map(str, a[:5])),
        doublets=a[5],
        parity_even=a[5] % 2 == 0,
        has_triplet=bool(sum(m.get(f"{i}{j}", 0) for i, j in SECTORS if i in (1, 2))),
        minimum_owners=max(int(k[0]) + int(k[1] != "0") for k, v in m.items() if v),
        fits_compressed_placements=all(
            m.get(f"{i}{j}", 0) <= capacity(i, j) for i, j in SECTORS
        ),
        fits_one_determinant=m.get("32", 0) <= 1,
    )


def algebra():
    certify()
    models = {
        "one_plus_three": {"01": 1, "10": 1, "12": 1, "21": 1, "30": 1},
        "two_no_triplet": {"01": 1, "30": 1, "31": 3, "32": 2},
        "two_wrong_parity": {
            "01": 1,
            "02": 1,
            "10": 2,
            "11": 1,
            "22": 4,
            "31": 1,
            "32": 2,
        },
        "three_with_triplet": {
            "01": 1,
            "02": 2,
            "10": 2,
            "11": 4,
            "22": 10,
            "31": 1,
            "32": 3,
        },
    }
    for factor in (1, 5):
        a, b = 1 + 36 * factor, 1 + 48 * factor
        y = 2 * a
        models[f"lift_{factor}"] = {
            "01": 2 * y - 3 * b,
            "10": 3 * b - y,
            "12": y - b,
            "21": b,
            "30": 3 * b - y,
            "32": y + 3 * b,
        }
    results = {k: evaluate(v) for k, v in models.items()}
    assert [k for k, v in results.items() if not v["parity_even"]] == [
        "two_wrong_parity"
    ]
    assert results["three_with_triplet"]["fits_compressed_placements"]
    assert not results["three_with_triplet"]["fits_one_determinant"]
    return dict(
        component_order=[
            "colour cube",
            "mixed colour",
            "mixed weak",
            "gravitational",
            "abelian cube",
        ],
        compressed_placements={f"{i}{j}": capacity(i, j) for i, j in SECTORS},
        checked_sectors=len(SECTORS),
        examples=results,
    )
