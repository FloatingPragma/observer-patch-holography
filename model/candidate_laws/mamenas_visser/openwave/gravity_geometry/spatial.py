"""Spatially distinct endpoint records from the actual deepest USB screens."""

import numpy as np
from scipy.stats import beta
from common import USB, result

CELLS_PER_FACE = 32768
RISK = 0.01 / (2 * 2 * 4 * 4)  # levels, pairs, sector strata and output cells


def extract(level):
    n = 20 * 4**level
    size = n // 20
    data = np.memmap(USB / f"L{level}.internal", dtype=np.uint8, mode="r", shape=(n, 9))
    counts = np.zeros((2, 4, 2, 2), dtype=np.int64)
    for face in range(20):
        start = face * size + (size - CELLS_PER_FACE) // 2
        row = data[start : start + CELLS_PER_FACE].astype(np.uint32)
        word = row[:, 0] + 256 * row[:, 1]
        out = row[:, 6] + 256 * row[:, 7] + 65536 * row[:, 8]
        for pos, q in enumerate((1, 3)):
            sec = 2 * (word & 1) + ((word >> q) & 1)
            col = 2 * (out & 1) + ((out >> (12 + q)) & 1)
            counts[pos] += np.bincount(4 * sec + col, minlength=16).reshape(4, 2, 2)
    return counts


def bounds(count):
    n = int(count.sum())
    return (
        np.where(count == 0, 0, beta.ppf(RISK / 2, count, n - count + 1)),
        np.where(count == n, 1, beta.ppf(1 - RISK / 2, count + 1, n - count)),
    )


def product(p):
    return np.outer(p.sum(axis=1), p.sum(axis=0))


def run():
    ref, held = extract(12), extract(13)
    rows = []
    for i, q in enumerate((1, 3)):
        for k in range(4):
            x, y = ref[i, k], held[i, k]
            r = x / x.sum()
            p = y / y.sum()
            lo, hi = bounds(x)
            pl, ph = bounds(y)
            row = dict(
                pair=[0, q],
                initial_sectors=[k // 2, k % 2],
                reference=x.tolist(),
                held=y.tolist(),
                covariance=float(p[1, 1] - product(p)[1, 1]),
            )
            if np.min(lo) > 0:
                scores = np.log(product(r) / r)
                delta = (product(p) - p)[0, 0]
                # A 2x2 table minus the independent table at the same marginals
                # has one degree of freedom. Bound its 00 entry and the log odds.
                low_delta = pl[0, 1] * pl[1, 0] - ph[0, 0] * ph[1, 1]
                high_delta = ph[0, 1] * ph[1, 0] - pl[0, 0] * pl[1, 1]
                weight = scores[0, 0] - scores[0, 1] - scores[1, 0] + scores[1, 1]
                # The marginal logs cancel exactly in this alternating sum.
                low_w = np.log(lo[0, 1] * lo[1, 0] / (hi[0, 0] * hi[1, 1]))
                high_w = np.log(hi[0, 1] * hi[1, 0] / (lo[0, 0] * lo[1, 1]))
                extremes = [
                    a * b for a in (low_delta, high_delta) for b in (low_w, high_w)
                ]
                row.update(
                    independent_minus_common_nats=float(delta * weight),
                    simultaneous_99=[min(extremes), max(extremes)],
                )
            rows.append(row)
    return dict(cells_per_level=20 * CELLS_PER_FACE, first_cut=True, rows=rows)


if __name__ == "__main__":
    result("spatial", run())
