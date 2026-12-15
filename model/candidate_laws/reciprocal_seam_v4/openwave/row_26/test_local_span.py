"""Local slab widths from the two-end transverse pilot, checked on all holders."""

import numpy as np

from . import slab

# Level, population, counts above b/4 at 1 and 2 hops, RMS in 1e-5 units.
ROWS = (
    (1, 80, (23, 57), (17131, 27723)),
    (2, 317, (48, 119), (10034, 16131)),
    (3, 1278, (104, 263), (7138, 12103)),
    (4, 5113, (252, 754), (5484, 8787)),
)


def test_local_spans():
    b = slab.pilot()[1][1]
    assert 0.52573111 < b < 0.52573112
    for level, n, counts, rms in ROWS:
        _, names, _, incidence, _, raw, grid, error = slab.recover(level)
        assert len(names) == n and max(abs(incidence).sum(axis=0).A1) <= 3
        assert np.all(np.diff(incidence.indptr) == 2)
        ends = incidence.indices.reshape(-1, 2)
        z = grid[:, 1]
        lo = hi = z
        tol = 2 * int(error[1])
        mixed = int(np.count_nonzero(raw[:, 1]))
        for r in (1, 2):
            low, high = lo.copy(), hi.copy()
            for i, j in (ends.T, ends.T[::-1]):
                np.minimum.at(low, i, lo[j])
                np.maximum.at(high, i, hi[j])
            lo, hi = low, high
            span = hi - lo
            delta = span - slab.S // 2
            # Distances from the threshold exceed .0001 in the chart.
            assert (int(min(abs(delta))) - tol) * 52573111 > 2 * slab.S * 10000
            assert np.count_nonzero(delta > 0) == counts[r - 1]
            # Square in Python integers, with the full error on each difference.
            small = sum(max(0, int(x) - tol) ** 2 for x in span)
            big = sum((int(x) + tol) ** 2 for x in span)
            assert big <= 4 * r * (2**r - 1) * mixed * slab.S**2
            c = rms[r - 1]
            assert 52573111**2 * small > n * ((2 * c - 1) * 1000 * slab.S) ** 2
            assert 52573112**2 * big < n * ((2 * c + 1) * 1000 * slab.S) ** 2
            if level == 2 and r == 1:
                sites = np.searchsorted(names, [152, 288, 291, 290])
                assert max(abs(span[sites] - np.array([0, 0, slab.S, slab.S]))) <= tol
            if level == 4 and r == 1:
                quiet = abs(incidence).T @ abs(raw[:, 1]) == 0
                assert names[quiet & (delta > 0)].tolist() == [655, 1722, 2362, 3441]
