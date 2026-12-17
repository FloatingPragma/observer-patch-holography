"""Infer the wave operator without the face chart or the launch key.

Propose a signed alignment and rational operator numerically. Certify
the proposal with integer products and an exact residual bound. All
columns are recovered, including the spatially constant ambiguity.
"""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor, lcm, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "lap_tapes.json.gz"
Q = 10**4
EPS = F(5, 10**11)
WIDTH = F(3, 10**7)


def samples():
    return json.loads(gzip.decompress(DATA.read_bytes()))


def recover_signs(raw):
    # One global reversal of the prepared circulations is immaterial.
    v = np.linalg.svd(raw[:, 1].astype(float), full_matrices=False)[2][-1]
    return np.where(v * v[0] > 0, 1, -1)


def inverse(y, scale):
    n = y.shape[1]
    q = np.rint(np.linalg.pinv(y / scale, rcond=1e-8) * Q).astype(np.int64)
    g = int(abs(q).sum(axis=1).max())
    if g * int(abs(y).max()) >= 2**62 or n * Q * scale >= 2**62:
        raise ValueError("Inverse product outside int64")
    # Denominator n Q scale. Object arithmetic after the safe product.
    err = (q @ y).astype(object) * n + Q * scale
    err[np.diag_indices(n)] -= n * Q * scale
    defect = F(int(abs(err).sum(axis=1).max()), n * Q * scale)
    if defect >= 1:
        raise ValueError("A missing wave direction")
    return F(g, Q), defect


def propose(y, z, cap):
    trial = np.linalg.pinv(y.astype(float), rcond=1e-8) @ z
    # Subtract a column constant. The proof tests this choice against
    # every allowed array, even one with no missing off-diagonal entries.
    x = trial.copy()
    np.fill_diagonal(x, -np.inf)
    trial -= x.max(axis=0)
    return [
        [F(2, 3) * F(1.5 * float(r)).limit_denominator(cap) for r in row]
        for row in trial
    ]


def restrictions(p, cap):
    n = len(p)
    denominators = []
    for i, row in enumerate(p):
        if sum(row) != 0 or not 0 <= row[i] <= F(2, 3):
            raise ValueError("Incompatible total or diagonal")
        off = row[:i] + row[i + 1 :]
        if max(off) != 0:
            raise ValueError("Positive entry or no zero witness")
        k = lcm(*[(F(3, 2) * v).denominator for v in row])
        if k > cap:
            raise ValueError("Row denominator too large")
        denominators.append(k)
    if any((p[i][j] == 0) != (p[j][i] == 0) for i in range(n) for j in range(i)):
        raise ValueError("Different two-way support")
    return denominators


def residual(y, z, p, scale):
    # ||Y Pi P - Z|| entrywise, with Pi removing the row means.
    n = len(p)
    r = (n * y - y.sum(axis=1, keepdims=True)).astype(object)
    m = F(0)
    largest = F(0)
    for j in range(n):
        col = [row[j] for row in p]
        largest = max(largest, sum(map(abs, col)))
        den = lcm(*(v.denominator for v in col))
        err = r @ np.array([int(den * v) for v in col], dtype=object) - z[:, j].astype(
            object
        ) * (n * den)
        m = max(m, F(int(abs(err).max()), n * scale * den))
    return m, largest


def certify(rows, p, cap, scale=10**11, epsilon=EPS):
    n = len(p)
    ks = restrictions(p, cap)
    y = rows[:, 1]
    z = 2 * y - rows[:, 0] - rows[:, 2]
    gain, defect = inverse(y, scale)
    # Required of the generating comparison, with the unknown signs.
    # Any two admissible choices differ by the common sign only.
    if any(
        int(abs(row.sum())) > n * epsilon * scale for triplet in rows for row in triplet
    ):
        raise ValueError("Inconsistent lap orientations")
    b = gain / (1 - defect)
    orientation = 2 * b * n * epsilon
    if orientation >= 1:
        raise ValueError("Unresolved lap reversal")
    err, col_norm = residual(y, z, p, scale)
    if err > (4 + 2 * col_norm) * epsilon:
        raise ValueError("Incompatible recurrence")
    # If P' is any generating array with the same sign and conservation
    # rules, P'-P has oscillation at most 'spread' down each column.
    spread = 2 * b * (err + (4 + 2 * n) * epsilon)
    coarse = (n - 1) * spread
    refined = 2 * b * (err + (4 + 2 * (col_norm + n * coarse)) * epsilon)
    gap = F(2, 3 * cap * max(ks))
    if refined >= min(gap, WIDTH):
        raise ValueError("Unresolved step weights")
    return {
        "gain": float(gain),
        "defect": float(defect),
        "orientation_upper": float(orientation),
        "recurrence_error": float(err),
        "operator_one_norm": float(col_norm),
        "first_spread": float(spread),
        "spread": float(refined),
        "continuous_entry_error": float((n - 1) * refined),
        "largest_reduced_denominator": max(ks),
        "entry_gap": float(gap),
        "directions": n - 1,
    }


def scale_free(p, total, width=WIDTH):
    """Invert P_ij = -sigma m_ij/k_i for unspecified sigma > 0.

    Assume symmetric integer incidences, degree <= k, sum(k) = total
    and P_ii <= 1. The proposal p and its residual test do not require
    that the true sigma equal the one used for rational rounding.
    """
    n = len(p)
    diagonal = max(row[i] for i, row in enumerate(p))
    coarse = (n - 1) * width
    least = min(-v for row in p for v in row if v < 0)
    if min(least, (diagonal - coarse) / total) <= coarse:
        raise ValueError("Unresolved support")
    # Support agrees. A shared zero in each column makes width an
    # absolute error for every entry. Propagate detailed balance.
    low, high = {0: F(1)}, {0: F(1)}
    queue = [0]
    for i in queue:
        for j, v in enumerate(p[i]):
            if v < 0 and j not in low:
                a, b = -v, -p[j][i]
                low[j] = low[i] * (a - width) / (b + width)
                high[j] = high[i] * (a + width) / (b - width)
                queue.append(j)
    if len(queue) != n:
        raise ValueError("Disconnected response")
    lo = [total * low[i] / sum(high.values()) for i in range(n)]
    hi = [total * high[i] / sum(low.values()) for i in range(n)]
    k = list(map(ceil, lo))
    if k != list(map(floor, hi)) or min(k) < 1 or sum(k) != total:
        raise ValueError("Unresolved corner count")
    edges = [(i, j, -v) for i, row in enumerate(p) for j, v in enumerate(row) if v < 0]
    left = diagonal - width
    right = min(k[i] * (a + width) for i, _, a in edges)
    if right < left:
        raise ValueError("Inconsistent response scale")
    counts = [[0] * n for _ in p]
    for i, j, a in edges:
        m = ceil(k[i] * (a - width) / right)
        if m < 1 or m != floor(k[i] * (a + width) / left):
            raise ValueError("Unresolved multiplicity")
        counts[i][j] = m
    if any(counts[i][j] != counts[j][i] for i, j, _ in edges):
        raise ValueError("Asymmetric multiplicity")
    for i, row in enumerate(counts):
        d = sum(row)
        if not 0 < d <= k[i]:
            raise ValueError("Degree exceeds the available corners")
        row[i] = -d
        for j, m in enumerate(row):
            if m:
                left = max(left, k[i] * (abs(p[i][j]) - width) / abs(m))
                right = min(right, k[i] * (abs(p[i][j]) + width) / abs(m))
                if F(-2 * m, 3 * k[i]) != p[i][j]:
                    raise ValueError("Proposal uses different weights")
    if left > right:
        raise ValueError("No common response scale")
    return {
        "corners_by_canonical_name": k,
        "max_corner_interval_width": float(
            max(u - l for l, u in zip(lo, hi, strict=True))
        ),
        "max_shared_links": max(map(max, counts)),
        "scale_rational_bounds": [str(left), str(right)],
        "step_in_supplied_units": [sqrt(float(s / 6)) for s in (left, right)],
    }


def colours(p):
    # Repeatedly sort the incident weights paired with the current
    # names of the neighbours. No stored face ids enter a signature.
    labels = [0] * len(p)
    counts = []
    for _ in range(len(p)):
        codes = [
            (labels[i], tuple(sorted((v, labels[j]) for j, v in enumerate(r) if v < 0)))
            for i, r in enumerate(p)
        ]
        order = {t: i for i, t in enumerate(sorted(set(codes)))}
        counts.append(len(order))
        if len(order) == len(set(labels)):
            raise ValueError("Unresolved face correspondence")
        labels = [order[c] for c in codes]
        if len(order) == len(p):
            return labels, counts
    raise ValueError("Insufficient tags")


def canonical(p, labels):
    order = np.argsort(labels)
    return [[p[i][j] for j in order] for i in order]


def sparse(p):
    return [
        [[j, v.numerator, v.denominator] for j, v in enumerate(row) if v] for row in p
    ]


def decode(panel, cap, scale):
    raw = np.array(panel["triples"], dtype=np.int64)
    if raw.ndim != 3 or raw.shape[1] != 3 or abs(raw).max() > 10 * scale:
        raise ValueError("Malformed triple")
    signs = recover_signs(raw)
    rows = raw * signs
    y = rows[:, 1]
    z = 2 * y - rows[:, 0] - rows[:, 2]
    p = propose(y, z, cap)
    bounds = certify(rows, p, cap, scale)
    labels, counts = colours(p)
    ordered = canonical(p, labels)
    result = {
        "link": panel["link"],
        "unknown_step_given_total": scale_free(ordered, cap),
        "certificate": bounds,
        "lap_signs": signs.tolist(),
        "canonical_names": labels,
        "distinct_by_round": counts,
    }
    return result, ordered


def both(row, scale):
    reports = []
    agreed = None
    for panel in row["panels"]:
        report, p = decode(panel, row["corners_cap"], scale)
        if agreed is not None and agreed != p:
            raise ValueError("Different operators")
        reports.append(report)
        agreed = p
    return {
        "level": row["level"],
        "manifest_sha256": row["manifest_sha256"],
        "archive_sha256": row["archive_sha256"],
        "largest_write": max(row["centres"]) + 1,
        "lap_count": len(agreed),
        "triples_per_lap": len(row["centres"]),
        "panels": reports,
        "canonical_operator": sparse(agreed),
    }


def make():
    data = samples()
    return {
        "scope": "Two receivers independently infer the full free lap response. Unknown circuit permutations and reversals. Exact operator with registered step. With unknown step and specified total, exact weights and a step interval. Both assume an admissible response within the error budget.",
        "release": data["release"],
        "seed": data["seed"],
        "input_sha256": sha256(DATA.read_bytes()).hexdigest(),
        "error": float(EPS),
        "levels": [both(row, data["scale"]) for row in data["surveys"]],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
