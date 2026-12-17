"""Tests using the two recorded letters and the full ordered distance table."""

from fractions import Fraction as F
from itertools import combinations, product

import numpy as np

from . import all_sources as a
from . import meetings as m
from .test_motion import same, saved


def conditional(rows, counts):
    # Count the four BD outcomes for each choice of both launch signs.
    # Do not reduce to correlations before checking distinguishability.
    letters = m.letters(7)
    q = (letters[:, 1] != letters[:, 3]).astype(int)
    out = np.zeros((len(rows), 2, 2, 2, 2), dtype=np.int64)
    for n, row in enumerate(rows):
        kernel = np.array(row["terminal"])
        for i, j in product(range(2), repeat=2):
            gate = (letters[:, 1] == 1 - 2 * i) & (letters[:, 3] == 1 - 2 * j)
            profile = kernel[:, gate].sum(axis=1)
            for weight, (u, v) in zip(counts, a.PAIRS, strict=True):
                p = (letters[:, u] != letters[:, v]).astype(int)
                np.add.at(out[n, :, :, i, j], (p, q), weight * profile)
        assert np.all(out[n].sum(axis=(2, 3)) == 32 * sum(counts) * row["unit"] ** 2)
    return out


def test_six_write_alias_and_eighth_reading():
    archive, report = m.read()
    rec = a.run(archive, report["fork"])
    same(rec, saved("meetcheck")["all_sources"])
    assert rec["determinant"] == -104697856 and F(rec["maximum_gain"]) < 3341
    # Independent check of the exact inverse as an integer identity.
    M = np.array(rec["matrix"])
    _, inv = a.inverse(M)
    scaled = (inv * 817952).astype(np.int64)
    assert np.array_equal(scaled @ M, np.eye(10, dtype=int) * 817952)
    x, y, z = rec["trials"][:3]
    rows = report["fork"]["trials"]
    first = conditional(rows, x["counts"])
    second = conditional(rows, y["counts"])
    assert np.array_equal(first[:7], second[:7])
    assert not np.array_equal(first[7], second[7])
    # Stop at eight on all copies. Score the terminal letters without
    # using any of the nine responses that determined the weights.
    h = conditional(rows[-1:], z["counts"])[0]
    sign = np.array([1, -1])
    result = h @ (sign)
    parity = result @ sign
    measured = [
        F(int((parity * sign[:, None]).sum()), int(h.sum())),
        F(int((parity * np.outer(sign, sign)).sum()), int(h.sum())),
    ]
    assert [str(x) for x in measured] == z["eighth"] == ["921/28160", "49/5120"]


def test_fixed_assignments_and_all_subsets():
    rec = saved("meetcheck")["all_sources"]
    positions = {"A": (0, -2), "C": (0, 0), "E": (0, 2), "F": (1, -1), "G": (1, 1)}

    def square(i, j):
        u, v = positions[i]
        x, y = positions[j]
        return 3 * (u - x) ** 2 + (v - y) ** 2

    def distance(src, dst):
        return (
            min(
                sum(square(i, j) for i, j in zip(src, tar, strict=True))
                for tar in (dst, dst[::-1])
            )
            // 2
        )

    names = rec["order"]
    D = np.array([[distance(i, j) for j in names] for i in names])
    np.testing.assert_array_equal(D, rec["squared_over_b2"])
    # Centre the Gram at the centroid instead of the first point.
    counts = {}
    for k in range(4, 11):
        L = np.eye(k) - 1 / k
        for ix in combinations(range(10), k):
            w = np.linalg.eigvalsh(-L @ D[np.ix_(ix, ix)] @ L / 2)
            rank = -1 if w.min() < -1e-9 else int((w > 1e-9).sum())
            key = (str(k), str(rank))
            counts[key] = counts.get(key, 0) + 1
    assert counts == {
        (n, k): v for n, row in rec["ranks_by_size"].items() for k, v in row.items()
    }
    assert len(rec["largest_at_most_three"]) == 9
    assert all(len(row) == 6 for row in rec["largest_at_most_three"])
    assert sum(counts.values()) == 848
    # AC is the test point, CF the forced midpoint of AF and EF.
    ix = [names.index(x) for x in ("AC", "AF", "CF", "EF")]
    d = D[np.ix_(ix, ix)]
    assert d[1, 2] == d[2, 3] == 2 and d[1, 3] == 8
    assert (d[0, 1] + d[0, 3]) / 2 - d[1, 3] / 4 == 1 and d[0, 2] == 2
