"""Check the two singlets and the sensitivity of the unprojected comparison."""

import numpy as np

from . import unrestricted as u


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0)


def test_singlets():
    e = np.cross(np.eye(3)[:, None], np.eye(3)[None])
    x = np.einsum("ijk,mnl->ijklmn", e, e)
    y = x.swapaxes(2, 3)
    vectors = np.stack(
        [(x - y).ravel() / np.sqrt(48), (x + y).ravel() / np.sqrt(96)], axis=1
    )
    check(vectors.T @ vectors, np.eye(2))
    h = u.colour(u.PATH)
    check(h @ vectors, 16 * vectors / 3)
    for i in (0, 2, 4):
        pair = u.swap(i, i + 1)
        check(pair @ vectors, vectors * [-1, 1 if i == 2 else -1])
        assert (pair @ h - h @ pair).nnz == 0
    crossed = u.swap(1, 2)
    check(
        vectors.T @ (crossed @ vectors), [[0, -1 / np.sqrt(2)], [-1 / np.sqrt(2), -0.5]]
    )
    broken = u.colour(u.PATH, loss=0.5)
    middle = u.swap(2, 3)
    assert (middle @ broken - broken @ middle).nnz > 0


def test_unprojected_thresholds():
    report = u.run()
    for name, c, full, count in (
        ("apart", 8, 63 / 5, 81),
        ("split", 20 / 3, 49 / 5, 9),
        ("connected", 16 / 3, 8, 2),
        ("extra_middle", 20 / 3, 101 / 10, 1),
        ("three_each", 28 / 3, 143 / 10, 1),
    ):
        item = report[name]
        check([item["colour"], item["full"], item["multiplicity"]], [c, full, count])
        check(item["all_odd_range"], [int(name != "connected"), 1])
    check(u.floor(u.PATH[1:])["full"], 49 / 5)
    check(u.floor(u.PATH[:1], (3, 3, 3))["full"], 49 / 5 + 63 / 10)
    q = report["half_cross"]
    check(q["full"], 8 + 13 / 6 - np.sqrt(21) / 2)
    check(q["all_odd_range"], (1 + 4.5 / np.sqrt(21)) / 3)
