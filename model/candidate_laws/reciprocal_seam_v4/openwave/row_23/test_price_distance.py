"""Independent charged-front and mixed-action checks."""

from itertools import combinations
import json

import numpy as np

from . import price_distance as p

DATA = json.loads(p.OUT.read_bytes())


def test_replay():
    new = p.read()
    for arm in ("nominal", "changed"):
        for key, values in new.pop(arm).items():
            np.testing.assert_allclose(values, DATA[arm][key], atol=2e-12, rtol=0)
    assert new == {k: v for k, v in DATA.items() if k not in ("nominal", "changed")}
    assert new["tag2_max"] == 0


def test_distances():
    launch = json.loads(p.fp.OUT.read_bytes())["cases"][0]
    w = p.fp.contrast(*launch["rates"]["0125"][:2])
    for arm in ("nominal", "changed"):
        prices = np.array(DATA[arm]["prices"])
        coord = (prices[0] - prices[1]) * (6 / w)
        length = np.ones(11)
        if arm == "changed":
            length[7] += 0.5
        z = np.r_[0, np.cumsum(length)][2:10]
        np.testing.assert_allclose(coord - coord[0], z - z[0], atol=1e-9, rtol=0)
        for i, j, k, last in combinations(range(8), 4):

            def d(a, b):
                return abs(coord[a] - coord[b])

            assert abs(d(i, k) + d(j, last) - d(i, last) - d(j, k)) < 1e-9
            assert abs(d(i, k) + d(j, last) - d(i, j) - d(k, last) - 2 * d(j, k)) < 1e-9
        total, exchange = np.moveaxis(np.array(DATA[arm]["cross"]), 2, 0)
        np.testing.assert_allclose(
            exchange, (2 - np.eye(6)) * np.pi / 4, rtol=0, atol=1e-12
        )
        mixed = -18 * np.diff(np.diff(total - exchange, axis=0), axis=1)
        target = np.eye(5) + np.eye(5, k=-1)
        if arm == "changed":
            target[3, 3] += 0.5
        np.testing.assert_allclose(mixed, target, rtol=0, atol=1e-9)
        assert np.linalg.svd(mixed, compute_uv=False)[-1] > 0.28


def test_geometry_of_the_eight_arrivals():
    data = DATA["nominal"]
    reports = iter(data["reports"])
    d = np.zeros((8, 8))
    for i, j in combinations(p.SITES, 2):
        for a, b in ((i, j), (j, i)):
            first = next(k for k, r in enumerate(next(reports)) if r > 0.003)
            wait = int((a % 2 == 0) != (b > a))
            d[a - 2, b - 2] = first - wait
    assert next(reports, None) is None
    launch = json.loads(p.fp.OUT.read_bytes())["cases"][0]
    w = p.fp.contrast(*launch["rates"]["0125"][:2])
    x, y = np.array(data["prices"])
    price = np.abs(np.subtract.outer(x - y, x - y)) * (6 / w)
    np.testing.assert_allclose(price, d, atol=1e-9, rtol=0)

    j = np.eye(8) - np.ones((8, 8)) / 8
    t = np.arange(8)
    gram = -j @ (d**2) @ j / 2
    np.testing.assert_array_equal(gram, np.outer(t - 3.5, t - 3.5))
    assert np.linalg.matrix_rank(gram) == 1
    for radius in (2.5, 6.0):
        angle = t / radius
        points = np.column_stack((np.cos(angle), np.sin(angle), np.zeros((8, 2))))
        dots = points @ points.T
        np.fill_diagonal(dots, 1)
        np.testing.assert_allclose(radius * np.arccos(dots), d, atol=1e-12, rtol=0)

    # The final point wraps past the antipode, shortening the end-to-end arc.
    assert 2 * np.arccos(np.cos(7 / 2)) < d[0, 7]


def test_directed_counts():
    for arm in ("nominal", "changed"):
        data = DATA[arm]
        x, y = np.array(data["prices"])
        price = 18 * (x - y)
        reports = iter(data["reports"])
        for i, j in combinations(p.SITES, 2):
            delay = price[j - 2] - price[i - 2]
            costlier = arm == "changed" and i <= 7 < j
            assert abs(delay - (j - i) - 0.5 * costlier) < 1e-9
            for start, direction in ((i, 1), (j, -1)):
                wait = int((start % 2 == 0) != (direction == 1))
                rates = next(reports)
                first = next(n for n, r in enumerate(rates) if r > 0.003)
                assert first == j - i + wait and max(rates[:first]) == 0
                g = np.pi / 4

                def move(edge):
                    scale = 1.5 if arm == "changed" and edge == 7 else 1
                    d = scale * (1 if direction == 1 else 7) / 108
                    h = np.hypot(g, d / 2)
                    return (g * np.sin(h) / h) ** 2

                lead = np.prod([move(k) for k in range(i, j)])
                if wait:
                    lead *= 1 - move(start - start % 2)
                assert abs(rates[first] - lead) < 1e-12 and lead > 0.007
        assert next(reports, None) is None
