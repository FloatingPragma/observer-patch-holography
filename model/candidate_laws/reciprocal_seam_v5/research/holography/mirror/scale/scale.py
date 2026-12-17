"""Can measured temporal and spatial comparisons carry one conformal scale?"""

from math import exp

import numpy as np
from flint import arb, arb_mat, ctx

from . import readings as r

EPS = r.decoder.EPS
# Test prefixes as specified in the protocol. Weight 1 retains the signed test too.
PANELS = [(7, 0), (10, 1), (10, 2), (21, 1), (21, 2)]


def row(shots, unit, radii):
    return [
        arb(a) / unit + arb(0, arb(e) / 10**9)
        for a, e in zip(shots, radii, strict=True)
    ]


def covariance(values):
    means = [2 * p - 1 for p in values[: r.N]]
    matrix = [[arb(0) for _ in means] for _ in means]
    for (i, j), p in zip(r.PAIRS, values[r.N :], strict=True):
        matrix[i][j] = matrix[j][i] = 2 * p - 1 - means[i] * means[j]
    return matrix


def inverse(K, weight, signed=False):
    if K.contains(0):
        return None
    if signed:
        return 1 / K
    return 1 / (abs(K) ** 2 if weight == 1 else abs(K))


def excludes(K, n, weight):
    """Verify a nonsingular inverse-kernel minor by a scaled interval norm."""
    A = [
        [arb(0) if i == j else inverse(K[i][j], weight, weight == 0) for j in range(n)]
        for i in range(n)
    ]
    if any(y is None for line in A for y in line):
        return False
    centre = np.array([[float(y.mid()) for y in line] for line in A])
    try:
        W = np.linalg.inv(centre)
        if not np.all(np.isfinite(W)):
            return False
        residual = arb_mat(np.eye(n).tolist()) - arb_mat(W.tolist()) * arb_mat(A)
        upper = arb_mat(
            [[residual[i, j].abs_upper() for j in range(n)] for i in range(n)]
        )
        d = np.linalg.solve(
            np.eye(n) - np.array(upper.tolist(), dtype=float), np.ones(n)
        )
    except np.linalg.LinAlgError:
        return False
    if min(d) <= 0 or not np.all(np.isfinite(d)):
        return False
    v = arb_mat(d[:, None].tolist())
    left = upper * v
    return all(left[i, 0] < v[i, 0] for i in range(n))


def quartet(K, i, j, weight):
    """Two arms at two epochs. U is optical lapse divided by arm separation."""
    a, c = 2 * i, 2 * j
    b, d = a + 1, c + 1
    values = [abs(K[u][v]) for u, v in ((a, b), (c, d), (a, c), (b, d), (a, d), (b, c))]
    if any(k.contains(0) for k in values):
        return None
    x, y, s, t, u, v = values
    P = (x * y / (s * t)).sqrt()
    Q = (x * y / (u * v)).sqrt()
    if weight == 2:
        P, Q = P.sqrt(), Q.sqrt()
    return P.sqrt(), Q


def bracket(x):
    return [round(float(x.lower()) - 1e-9, 9), round(float(x.upper()) + 1e-9, 9)]


def dates(K, weight):
    violated = []
    unresolved = []
    first = {}
    for t in range(10):
        pairs = [
            quartet(K, i, j, weight)
            for i, j in ((t, t + 1), (t + 1, t + 2), (t, t + 2))
        ]
        invalid = False
        for q in pairs:
            if q and not q[1].overlaps(abs(1 - q[0] ** 2)):
                invalid = True
        if all(pairs):
            (a, q), (b, _), (c, _) = pairs
            invalid = invalid or not (a + b).overlaps(c)
            if t == 0:
                first = {
                    "U01": bracket(a),
                    "U12": bracket(b),
                    "U02": bracket(c),
                    "cross_01": bracket(q),
                    "required_cross_01": bracket(abs(1 - a**2)),
                }
        if invalid:
            violated.append(t + 1)
        else:
            unresolved.append(t + 1)
    return {"violations": len(violated), "unresolved": unresolved, "first": first}


def diagnose(K):
    return {
        "rank": [excludes(K, n, w) for n, w in PANELS],
        "epochs": [dates(K, w) for w in (1, 2)],
    }


def summary(rows):
    return {
        "rank_exclusions": [
            sum(int(i) for i in hits)
            for hits in zip(*[d["rank"] for d in rows], strict=True)
        ],
        "triple_failures": [
            sum(d["epochs"][i]["violations"] for d in rows) for i in (0, 1)
        ],
        "first_three_failures": [
            sum(1 not in d["epochs"][i]["unresolved"] for d in rows) for i in (0, 1)
        ],
    }


def evaluate():
    assert r.hashes() == r.read("seal")
    r.verify()
    y = r.read("held")
    pred = r.read("forecast")
    bound = pred["allowance_billionths"]
    unit = pred["unit"]
    same = [12000] * 300
    truth = [row(v, r.SHOTS, same) for v in y]
    history = [row(w, unit, u) for w, u in zip(pred["predictions"], bound, strict=True)]
    swap = [i ^ 1 for i in range(r.N)] + [
        r.N + r.PAIRS.index(tuple(sorted((i ^ 1, j ^ 1)))) for i, j in r.PAIRS
    ]
    assert sorted(swap) == list(range(300))
    changed = failed = 0
    for raw, (a, b) in enumerate(zip(truth, history, strict=True)):
        for i, b0 in enumerate(b):
            assert b0.contains(arb(y[raw][i]) / r.SHOTS)
            if swap[i] != i:
                changed += 1
                failed += int(not b0.overlaps(a[swap[i]]))
    summaries = {}
    radios = []
    for name, data in [("central", history), ("arms", truth)]:
        rows = [diagnose(covariance(q)) for q in data]
        summaries[name] = summary(rows)
        summaries[name]["first_row"] = rows[0]
        radios.append(
            [
                {
                    "rank": x["rank"],
                    "triples_unresolved": [a["unresolved"] for a in x["epochs"]],
                }
                for x in rows
            ]
        )
    independent = sum(
        int(not covariance0[i][j].contains(0))
        for covariance0 in map(covariance, truth)
        for i, j in r.PAIRS
    )
    peak = max(
        abs(v / r.SHOTS - x / unit)
        for a, b in zip(y, pred["predictions"], strict=True)
        for v, x in zip(a, b, strict=True)
    )
    bins = (len(r.HELD) + len(r.CAL)) * (300 + 48)
    return {
        "manifest": r.stream.PIN,
        "preparations": r.HELD,
        "apertures": r.DATES,
        "bins": bins,
        "sampling_union_upper": 2
        * bins
        * exp(-2 * r.SHOTS * (float(EPS) - 1e-10) ** 2),
        "predictions": len(y) * 300,
        "max_error": round(peak, 11),
        "max_allowance": max(map(max, bound)) / 10**9,
        "arm_swap_failures": [failed, changed],
        "independent_copies_failures": [independent, len(y) * len(r.PAIRS)],
        "panels": PANELS,
        **summaries,
        "rows_by_channel": radios,
    }


def run():
    with ctx.workprec(128):
        return evaluate()


if __name__ == "__main__":
    report = run()
    r.write("result", report)
    print(
        {
            k: v
            for k, v in report.items()
            if k not in ("preparations", "apertures", "rows_by_channel")
        }
    )
