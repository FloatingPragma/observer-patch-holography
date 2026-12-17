"""Four directional pairs recover the entire selected joint probability table.

Only anonymous calibration filters choose the inverse. Its first consumer
sees no station names, graph, direct site tests or model of field propagation.
"""

import json
from fractions import Fraction as Q
from itertools import combinations

import numpy as np

from .light_motion import INTEGRAL, OUTPUT, RAW
from .light_score import EPS, N
from .registration import digest


def inverse(matrix):
    """Gauss-Jordan over rational numbers from recorded integer counts."""
    n = len(matrix)
    rows = [
        list(map(Q, row)) + [Q(i == j) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[pivot], rows[i] = rows[i], rows[pivot]
        rows[i] = [t / rows[i][i] for t in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [
                    a - rows[j][i] * b for a, b in zip(rows[j], rows[i], strict=True)
                ]
    assert all(row[:n] == [int(i == j) for j in range(n)] for i, row in enumerate(rows))
    return [row[n:] for row in rows]


def filters(lab):
    a = [[Q(1)] * 9]
    for scan in lab["scans"]:
        f = []
        for poses in scan["booked"]:
            values = []
            for bins in poses:
                # Cosine cohort only. Sum over both field signs and the source.
                num = sum(sum(z[1::2]) - sum(z[2::2]) for z in bins[0])
                values.append(Q(num, N))
            t, p, m = values
            f.append((3 * (2 * t - p - m) / 4, 3 * (m - p) / 4))
        a.extend(map(list, zip(*f, strict=True)))
    return a


def select(a):
    opts = []
    for arms in combinations(range(5), 4):
        use = [0] + [2 * t + j for t in arms for j in (1, 2)]
        left = inverse([a[i] for i in use])
        if left is None:
            continue
        size = max(sum(map(abs, row)) for row in left)
        opts.append((size, arms, use, left))
    if not opts:
        raise ValueError("No four independent directional pairs")
    norm, arms, use, left = min(opts)
    if 9 * norm * 3 * EPS >= 1:
        raise ValueError("Filters unresolved")
    return float(norm), arms, use, np.array(left, object)


def counts(scans):
    # scan, cut, orientation, cohort, source, two sign indices, colour.
    r = np.array([s["unknown"] for s in scans], np.int64)
    assert r.shape == (6, 6, 3, 2, 2, 9) and not r[..., 0].any()
    assert (r >= 0).all() and (r.sum(axis=(-1, -2)) == N).all()
    r = r[..., 1:].reshape((6, 6, 3, 2, 2, 4, 2))
    # Use one arm for the normalization of every joint event.
    # Integer numerators at denominator 4N. Bounded by 12N < 2^63.
    b = [4 * r[0, :, 0].sum(axis=-1)]
    for batch in r:
        t, p, m = np.moveaxis(batch[..., 0] - batch[..., 1], 1, 0)
        b.extend((3 * (2 * t - p - m), 3 * (m - p)))
    return np.array(b).reshape(13, -1).astype(object)


def read(lab):
    a = filters(lab)
    norm, arms, use, left = select(a)
    b = counts(lab["scans"])
    numerator = left @ b[use]
    omitted = sorted(set(range(13)) - set(use))
    discrepancy = float(
        abs(np.array(a, object)[omitted] @ numerator - b[omitted]).max() / (4 * N)
    )
    x = np.array(numerator / (4 * N), float)
    assert max(
        abs(Q.from_float(y) - t / (4 * N))
        for y, t in zip(x.flat, numerator.flat, strict=True)
    ) < Q(1, 10**14)
    radius = 6 * EPS * norm + 9 * INTEGRAL + 1e-12
    assert discrepancy < 9 * radius + 6 * EPS
    table = x.reshape(9, 6, 2, 2, 4).transpose(1, 0, 2, 3, 4)
    assert table.min() >= -radius
    assert abs(table.sum(axis=(1, 3, 4)) - 1).max() <= 72 * radius
    return {
        "scans": list(arms),
        "norm": norm,
        "radius": radius,
        "omitted_error": discrepancy,
        "rank_defect_bound": 9 * norm * 3 * EPS,
        "min_terminal": table[-1].min(),
        "joint": table.tolist(),
    }


def compare(result, motion):
    p, w = [np.array(result[t]["joint"]) for t in "PW"]
    gap = abs(p - w[:, motion["agreement"]["matching"]]).max()
    assert gap < sum(x["radius"] for x in result.values())
    for k in "PW":
        r = result[k]
        a = np.array(r["joint"])
        m = motion["surveys"][k]
        # Sum to the earlier estimate from five scans.
        gap1 = abs(
            a.sum(axis=(3, 4)) - np.array(m["history"]["probability"])[:, :, None]
        ).max()
        assert gap1 < 8 * r["radius"] + m["history"]["probability_radius"]
        r["probability_gap"] = gap1
    return gap


def conditional(table, site, eye, radius):
    # The two electric bits are read on the sine cohort. Retain both
    # source outcomes. A position-independent field has zero contrast.
    signs = ([1, 1, -1, -1], [1, -1, 1, -1])[eye]
    row = table[site, 1].sum(axis=0)
    total = row.sum()
    if total <= 8 * radius:
        raise ValueError("Conditional comparison unresolved")
    value = (row @ signs) / total
    return value, 8 * radius * (1 + abs(value)) / (total - 8 * radius)


def contrast(table, letters, radius):
    answers = {}
    for i, pair in enumerate(("WZ", "XT")):
        (a, da), (b, db) = [
            conditional(table, letters.index(s), i, radius) for s in pair
        ]
        answers[pair] = {
            "means": [a, b],
            "difference": a - b,
            "radius": da + db,
            "lower": a - b - da - db,
        }
    return answers


def open_queries(r, track, letters, checks):
    q = np.array([checks[s] for s in letters])[:, :, :, 1:] / N
    direct = [q]
    for visit in reversed(track["motion"]["intervals"]):
        q = q.copy()
        for edge in visit["crossings"]:
            i, j = edge["from"], edge["to"]
            q[i] += q[j]
            q[j] = 0
        direct.append(q)
    check = np.array(direct[::-1])
    err = abs(np.array(r["joint"]) - check)
    assert err.max() < r["radius"] + 9 * EPS
    recovered = contrast(np.array(r["joint"])[-1], letters, r["radius"])
    queried = contrast(check[-1], letters, EPS + INTEGRAL)
    for pair, record in recovered.items():
        actual = queried[pair]
        assert (
            abs(record["difference"] - actual["difference"])
            <= record["radius"] + actual["radius"]
        )
    return {
        "terminal": err[-1].max(),
        "all": err.max(),
        "entries": int(err.size),
        "recovered": recovered,
        "queried": queried,
    }


def make():
    raw = json.loads(RAW.read_bytes())
    result = {k: read(lab) for k, lab in raw["labs"].items()}
    motion = json.loads(OUTPUT.read_bytes())
    assert motion["input"] == digest(RAW)
    gap = compare(result, motion)
    opened = {
        k: open_queries(
            result[k], motion["surveys"][k], raw["opened"][k], raw["checks"]
        )
        for k in result
    }
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input": digest(RAW),
        "map": digest(OUTPUT),
        "order": [
            "cut",
            "anonymous_site",
            "cos_or_sin",
            "unchanged_or_changed",
            "++,+-,-+,--",
        ],
        "surveys": result,
        "agreement": gap,
        "direct": opened,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
