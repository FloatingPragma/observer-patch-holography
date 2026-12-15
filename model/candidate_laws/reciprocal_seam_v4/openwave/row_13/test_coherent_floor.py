"""Independent physical-hop check of every near-contact comparison."""

from fractions import Fraction
import json
import numpy as np

from . import coherent_floor as c


def test_contact_cost_and_sign():
    # Genuine kinetic mixing across the split. The PSD remainder has rank one.
    mat = np.array([[4, -6], [-6, 9]])
    v = np.array([2, -3])
    assert np.array_equal(mat, np.outer(v, v))
    assert np.array_equal(6 * np.array([[1, -1], [-1, 1]]) - mat, np.diag([2, -3]))
    # Ignoring the cross term would charge equal amplitudes a positive cost.
    assert np.ones(2) @ mat @ np.ones(2) == 1
    data = json.loads(c.OUT.read_bytes())
    assert c.report() == data


def test_against_physical_neighbours():
    z, _ = c.wall()
    bulk, positions, _ = c.s.exact_data()
    table = np.vstack([z, bulk]).astype(object)
    # Tuple indexed by the ranked positions relative to the nearest charge.
    idx = {}
    for i, row in enumerate(positions):
        idx[(*map(int, row - row[-1]), i % 4)] = i
    for shape, i in idx.items():
        front = shape[-1]
        y = shape[:4]
        # Directly recompute the internal flux assignment.
        field = sum(
            (sum(a <= j for a in y) - 4 * (y[front] <= j)) ** 2 for j in range(y[0], 0)
        )
        touching = sum(
            b == a + 1 and front not in (k, k + 1)
            for k, (a, b) in enumerate(zip(y, y[1:]))
        )
        edges = []
        for k in range(4):
            for step in [-1, 1]:
                if y[k] + step in y:
                    if front == k:
                        edges.append((idx[(*y, k + step)], 0))
                    continue
                r = list(y)
                r[k] += step
                if r[-1] - r[0] > 24:
                    continue
                edges.append((idx[(*(a - r[-1] for a in r), front)], -r[-1]))
        for gap, amp in enumerate(table[:, i]):
            loss = 2 * touching * amp
            for m, shift in edges:
                if gap + shift >= 0:
                    loss += amp - table[min(gap + shift, c.DEPTH), m]
            price = c.e.F * field * amp + c.e.G * loss
            if gap == 0 and front != 3:
                price += c.e.G // 3 * amp
            assert price >= 108 * (188294 + (c.BONUS if gap == 0 else 0)) * amp
    assert Fraction(25, 108) > Fraction(188294 + c.BONUS, 10**6)
