"""Cross-check the radiation hand with a sparse dual graph and no normal modes."""

import unittest

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    neutral_clock, pair_radiation as light, pair_source,
)


def dual(chart):
    """Assemble by opposite faces, including both sides of bridges."""
    rows = [{} for _ in chart.areas]
    for sides in chart.sides:
        for i, s in sides:
            for j, t in sides:
                rows[i][j] = rows[i].get(j, 0) + s*t
    i, j, x = zip(*((i, j, v) for i, r in enumerate(rows) for j, v in r.items()))
    inv = sparse.diags(np.array(chart.areas, float)**-.5)
    return rows, inv @ sparse.csr_matrix((x, (i, j))) @ inv


def lower_pivots(rows, areas):
    """Count negative pivots with downward Schur rounding on C'C - A/64."""
    scale = 6*64*10**8
    matrix = [{j: x*scale for j, x in row.items()} for row in rows]
    for i, a in enumerate(areas):
        matrix[i][i] -= int(scale*a/64)
    left = set(range(len(rows)))
    while left:
        i = min(left, key=lambda j: (len(matrix[j]), j))
        left.remove(i)
        v = matrix[i]
        p = v.pop(i)
        yield p
        for j, x in v.items():
            r = matrix[j]
            del r[i]
            r[j] -= len(v)  # dominate all the entrywise rounding remainders
            for k, y in v.items():
                r[k] = r.get(k, 0) - x*y//p


def drive(chart, lap, case):
    """Drive the face recurrence, accumulating the unpropagated current separately."""
    root = np.sqrt(np.array(chart.areas, float))
    v = np.zeros_like(root)
    b = np.zeros_like(root)
    raw = np.zeros_like(root)
    current = np.zeros(len(chart.seams))
    for row in pair_source.drive(case):
        for i, j, delta in row:
            e = chart.index[tuple(sorted((i, j)))]
            d = delta if chart.seams[e] == (i, j) else -delta
            current[e] += d
            for f, sign in chart.sides[e]:
                v[f] += sign*d/root[f]
                raw[f] += sign*d/root[f]
        b -= v/3
        v += (lap @ b)/3
    # Ground one face. The arbitrary null component drops out of all contractions.
    inverse = spsolve(lap[1:, 1:].tocsc(), np.column_stack((raw, v))[1:])
    gradient = (current @ current-raw[1:] @ inverse[:, 0])/36
    return gradient, np.column_stack((v, b)), np.column_stack((np.r_[0., inverse[:, 1]], b-v/3))


def inverse_root(lap, rhs):
    """Midpoint resolvent quadrature for 1/Omega, on all three launches together."""
    ident = sparse.eye(lap.shape[0])
    w = lap @ (ident-lap/36)
    out = np.zeros_like(rhs)
    for t in (np.arange(48)+.5)*np.pi/96:
        matrix = np.cos(t)**2*w+(.6*np.sin(t))**2*ident
        out += (.6/48)*spsolve(matrix.tocsc(), rhs)
    return out


class PairRadiationTest(unittest.TestCase):
    def test_spectral_enclosure(self):
        chart = neutral_clock.optical_chart("full")
        rows, _ = dual(chart)
        for i, area in enumerate(chart.areas):
            self.assertLessEqual(sum(map(abs, rows[i].values())), 12*area)
            self.assertEqual(sum(rows[i].values()), 0)
        pivots = list(lower_pivots(rows, chart.areas))
        self.assertNotIn(0, pivots)
        self.assertEqual(sum(p < 0 for p in pivots), 1)

    def test_independent_dual_replay(self):
        chart = neutral_clock.optical_chart("full")
        _, lap = dual(chart)
        fields = [light.response(case) for case in pair_source.CASES]
        gradient, right, left = zip(*(drive(chart, lap, case) for case in pair_source.CASES))
        r = np.hstack(right)
        l = np.hstack(left)
        start = inverse_root(lap, r)

        def contract(x):
            return np.sum(l*x, axis=0).reshape(-1, 2).sum(axis=1)/36

        def check(value, expected):
            np.testing.assert_allclose(value, expected, rtol=0, atol=2e-11)

        check(gradient, [f.gradient for f in fields])
        check(contract(r), [f.work-f.gradient for f in fields])
        check(contract(start), [f.occupations.sum() for f in fields])
        cosine = sparse.eye(lap.shape[0])-lap/18
        prev, cur = start, cosine @ start-1j*r/3
        for n in range(1, max(light.DELAYS)+1):
            if n in light.DELAYS:
                check(np.exp(contract(cur-start)), [f.hand(n) for f in fields])
            prev, cur = cur, 2*(cosine @ cur)-prev

    def test_neutral_and_selector(self):
        chart = neutral_clock.optical_chart("full")
        for case in pair_source.CASES:
            neutral = light.response(case, False)
            self.assertEqual((neutral.gradient, neutral.work, neutral.hand(1024)), (0., 0., 1.))
            for center in (case[0], case[-1]):
                for tip in pair_source.TIPS[center]:
                    self.assertTrue(chart.bridge(chart.index[tuple(sorted((center, tip)))]))
            field = light.response(case)
            self.assertEqual(len(field.theta), 1677)
            self.assertAlmostEqual(np.angle(field.hand(1)), -(field.work-field.gradient)/3)
            self.assertLess(abs(field.hand(6)), .04)
            self.assertGreater(field.occupations @ field.theta*3, field.work-field.gradient)


if __name__ == "__main__":
    unittest.main()
