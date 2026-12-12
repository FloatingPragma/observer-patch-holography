"""Independent balance, routing, rank and sensitivity checks for the three hosts."""

from fractions import Fraction as F
import json
from itertools import product
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_01.closed_hosts import (
    measure as m,
)

FILE = m.HERE / "receipt.json"
DATA = json.loads(FILE.read_bytes())


def test_replay():
    assert json.dumps(m.run(), indent=2) + "\n" == FILE.read_text()


def test_all_solutions_and_dropped_preparations():
    counts = DATA["counts"]
    assert counts["tested"] == 376200
    expected = set()
    for i in range(22):
        for u, v in ((1, 0), (0, 1)):
            a, b, h = (i, i, 3 * i) if u else (75 - i, 74 - i, 65 - 3 * i)
            expected.add((a, b, h, str(u), str(v), str(F(-i - 1, 3))))
    assert {tuple(r) for r in counts["feasible"]} == expected
    for omitted, case in counts["omit"].items():
        u, v, c = map(F, case["charges"])
        assert u + v == 1 and 0 < u < 1
        for key, n, d in zip("ABC", (75, 74, 65), (1, 1, 3), strict=True):
            if key == omitted:
                assert all(
                    d * (1 + 3 * c) + a * u + (n - a) * v != 0 for a in range(n + 1)
                )
            else:
                x, y, colours = case[key]
                assert x + y == n + 2 * d and colours == 3 * d and x >= d and y >= d
                assert x * u + y * v + colours * c == 0


def test_sharp_error_margins():
    i, j = DATA["half"]["counts"]
    c = F(DATA["half"]["colour"])
    assert max(abs(i * c + (80 - i) * F(1, 2)), abs(j * c + (79 - j) * F(1, 2))) == F(
        1, 155
    )
    assert DATA["counts"]["example"] == [0, 0, 1]
    e = F(DATA["counts"]["min_incompatible_error"])
    assert e == F(1, 322)
    # Solve the three signed equalities at d=1 for a witness.
    for s, t in product((-1, 1), repeat=2):
        v = (s - t) * e
        u = 1 - v
        c = (s * e - 1 - 75 * v) / 3
        if abs(3 + 9 * c + u + 64 * v) == e:
            break
    else:
        raise AssertionError("No attaining assignment")
    assert u * v != 0


def test_absolute_and_relative():
    edges, primary = m.load_chart()
    assert primary == dict(
        load=80,
        initial_doubles=12,
        initial_vacancies=12,
        colour=32,
        initial_thirds=-46,
        settled_thirds=-46,
    )
    incidence = np.zeros((80, 105))
    for col, (a, b) in enumerate(edges):
        incidence[a, col], incidence[b, col] = 1, -1
    assert np.linalg.matrix_rank(incidence) == 79
    for key, recipe in m.layouts().items():
        d, c, n = m.inventory(recipe)
        k = DATA["prepared"][key]["quarter_control"]
        for charge, colours, upper in [
            ((0, -3, 1), c, n),
            ((-0.75, -2.25, 1), k["C"], k["U"]),
        ]:
            lab = m.label(recipe, upper, colours - c)
            q = m.source(lab, charge)
            f = np.linalg.lstsq(incidence, q, rcond=None)[0]
            np.testing.assert_allclose(incidence @ f, q, atol=1e-11, rtol=0)
        lab = m.label(recipe, n)
        q = m.source(lab, (-1.5, -1.5, 1))
        assert sum(q) == F(DATA["prepared"][key]["half_residual_thirds"]) != 0
        # Commission 1–3 alone on every copy, including the visitor recipe.
        # A supplied background lets halves pass every change check.
        ex = np.zeros(80)
        ex[0] = -sum(q)
        f = np.linalg.lstsq(incidence, q + ex, rcond=None)[0]
        f[list(edges).index((1, 3))] += 1.5
        q[1] = q[3] = -1.5
        np.testing.assert_allclose(incidence @ f, q + ex, atol=1e-11, rtol=0)
        assert d + c + n + len(recipe[1]) == 80


def test_delivery_and_schedule():
    edges, _ = m.load_chart()
    assert edges[1, 18] == 35 < edges[1, 3] == 36
    assert [x["exhaustive_schedule"] for x in DATA["prepared"].values()] == [
        [[36, 1, 3]],
        [[35, 1, 18]],
        [[8, 25, 66], [32, 10, 11], [36, 1, 3]],
    ]
    route = DATA["delivery"]["parked_route"]
    assert route[0] == 1 and route[-1] == 79 and 3 not in route
    assert all(
        (min(a, b), max(a, b)) in edges
        for a, b in zip(route[:-1], route[1:], strict=True)
    )
    assert sorted((coin, x, y) for coin, _, _, x, y in DATA["delivery"]["orders"]) == [
        (0, -3, 0),
        (0, 0, -3),
        (1, -3, 0),
        (1, 0, -3),
    ]
    assert all(F(row[2]) ** 2 == F(1, 4) for row in DATA["delivery"]["orders"])


def test_mean_closure_does_not_suffice():
    for n, d, a in [(75, 1, 60), (74, 1, F(296, 5)), (65, 3, 52)]:
        # U=+1, L=−4, C=+1 and D=−3.
        assert -3 * d + 3 * d + a - 4 * (n - a) == 0
    assert all(a - 4 * (74 - a) for a in range(75))
