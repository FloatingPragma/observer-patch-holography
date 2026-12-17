"""2a to 2b. Elapsed complete G returns from the two independent electric readers."""

import json
from hashlib import sha256
from itertools import combinations
from math import exp
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
EPS = 0.00027
N = 2**27


def normalize(x, error=EPS):
    width = np.ptp(x, axis=1)
    if np.any(width <= 2 * error):
        raise ValueError("No resolved contrast")
    return (x - x.min(1)[:, None]) / width[:, None], width


def packets(cal, query, labels, query_error=EPS):
    """Each last reading is withheld. Reflect for unknown sign of the gain."""
    from scipy.spatial import cKDTree

    x, y = cal[:, :-1], query[:, :-1]
    c, u = normalize(x)
    q, v = normalize(y, query_error)
    radius = 2 * (EPS / u.min() + np.max(query_error / v))
    bank = np.vstack((c, 1 - c))
    # Order has no role in the tree search. Resolve every row and its polarity.
    tree = cKDTree(bank)
    counts = tree.query_ball_point(
        q, r=radius + 1e-9, p=np.inf, workers=1, return_length=True
    )
    if not np.all(counts == 1):
        raise ValueError("Missing or ambiguous packet")
    indices = tree.query(q, k=1, p=np.inf, workers=1)[1]
    polarity = np.where(indices >= len(c), -1, 1)
    fit = indices % len(c)
    worst = np.max(abs(bank[indices] - q))
    assert worst + 1e-9 < radius
    i, j = x[fit].argmin(1), x[fit].argmax(1)
    rows = np.arange(len(q))
    t = (cal[fit, -1] - x[fit, i]) / u[fit]
    pred = (1 - t) * y[rows, i] + t * y[rows, j]
    # Raw frequencies in each family have radius EPS. Rescale with any replay gain.
    err = (query_error + EPS * (v + 2 * query_error) / (u[fit] - 2 * EPS)) * (
        1 + abs(t) + abs(1 - t)
    )
    residual = abs(query[:, -1] - pred)
    assert np.all(residual <= err)
    return (
        {
            "candidates": len(cal),
            "min_contrast": float(min(u.min(), v.min())),
            "normalized_radius": float(radius),
            "max_fit_error": float(worst),
            "max_holdout_error": float(residual.max()),
            "max_holdout_bound": float(err.max()),
            "max_holdout_fraction": float((residual / err).max()),
        },
        labels[fit],
        polarity,
    )


def survey(ref, direct, lag):
    # Thirteen taps including the holdout. The two records share no trial.
    idx = np.array([(s, d) for d in range(1, 86) for s in range(1024 - 12 * d)])
    idx = np.vstack(
        (
            idx,
            idx * [1, -1] + np.column_stack((12 * idx[:, 1], np.zeros(len(idx), int))),
        )
    )
    taps = idx[:, 0, None] + idx[:, 1, None] * np.arange(13)
    probe = np.r_[direct, lag[10, 1:1014]]
    # Reversing row order masks any association of the bank and queries.
    wide, ids, signs = packets(ref[taps], probe[taps[::-1]], idx)
    assert np.array_equal(ids, idx[::-1]) and (signs == 1).all()
    # Eleven stops. Hide the row keys, sort by hashes of the training triples.
    taps = [0, 1, 4, 2]
    raw = np.vstack((direct[:5], lag[1:, :5]))[:, taps]
    keys = [sha256(row[:3].astype("<f8").tobytes()).hexdigest()[:10] for row in raw]
    order = np.argsort(keys)
    assert len(set(keys)) == 11
    small, ids, signs = packets(
        ref[np.arange(11)[:, None] + taps], raw[order], np.arange(11)
    )
    assert np.array_equal(ids, order) and (signs == 1).all()
    small["dates"] = {keys[i]: int(k) for i, k in zip(order, ids, strict=True)}
    # Known unit spacing resolves any subinterval up to 1023, including zero.
    long_ref = np.r_[ref, lag[9, 1015:1021]]
    long_q = np.r_[probe, lag[10, 1014:1020]]
    taps = np.arange(1024)[:, None] + np.arange(7)
    spans, ids, signs = packets(long_ref[taps], long_q[taps[::-1]], np.arange(1024))
    assert np.array_equal(ids, np.arange(1024)[::-1]) and (signs == 1).all()
    return {"stops": small, "spans": spans, "strides": wide}


def rectangles(n, common=False):
    for i, j, k, l in combinations(range(n), 4):
        yield (i, j, k, l)
        if common:
            yield (i, k, j, l)
            yield (i, l, j, k)


def signature(t, rates, blocks, reserve=None):
    """Return log ratios and rigorous statistical allowances for the four terms."""
    vals = []
    errs = []
    for a, b, c, d in blocks:
        pairs = [tuple(sorted(z)) for z in ((a, c), (b, d), (a, d), (b, c))]
        if (2, 3) in pairs and reserve is not None and not len(reserve):
            continue
        x = np.array(
            [
                (reserve if ij == (2, 3) and reserve is not None else rates)[
                    t[:, ij[1]] - t[:, ij[0]]
                ]
                for ij in pairs
            ]
        )
        vals.append(np.log(x[0] * x[1] / (x[2] * x[3])))
        errs.append(-np.log1p(-EPS / x).sum(axis=0))
    return np.array(vals).T, np.array(errs).T


def intervals(ref, direct, lag):
    result = {}
    for n, common in [(4, False), (4, True), (5, False), (6, False)]:
        t = np.array([(0, *h) for h in combinations(range(1, 11), n - 1)])
        omit = [] if n == 6 else None
        x, u = signature(t, ref, rectangles(n, common), omit)
        y, v = signature(t, direct, rectangles(n, common), omit)
        score = (abs(y[:, None] - x) / (v[:, None] + u)).max(axis=-1)
        target = np.eye(len(t), dtype=bool)
        if n == 4:
            target |= ((t[:, -1, None] - t[:, ::-1])[:, None, :] == t).all(axis=2)
        if n == 4 and not common:
            keep = (t == [0, 3, 6, 9]).all(1)
            assert np.any((score <= 1) & ~target)
            score, target = score[keep], target[keep]
        assert score[target].max() < 1 and score[~target].min() > 1
        row = {
            "layouts": len(t),
            "ratios": len(x[0]),
            "max_match_fraction": float(score[target].max()),
            "min_wrong_fraction": float(score[~target].min()),
        }
        if n == 4 and not common:
            row["target_ratio"] = float(np.exp(y[keep, 0].item()))
        if n == 6:
            # Separate terminal cohorts, at one return plus the remaining delay.
            h = np.r_[0.0, lag[1, :10]]
            r, a = signature(t, ref, [(1, 2, 3, 4)])
            z, b = signature(t, direct, [(1, 2, 3, 4)], h)
            row["max_held_log_error"] = float(abs(z - r).max())
            row["max_held_fraction"] = float((abs(z - r) / (a + b)).max())
            assert row["max_held_fraction"] < 1
        result["four_common" if common else str(n)] = row
    return result


def make():
    raw = {s: (HERE / s).read_bytes() for s in ("rail_signals.json", "rail_lags.json")}
    s, l = map(json.loads, raw.values())
    digests = {k: sha256(v).hexdigest() for k, v in raw.items()}
    source = {k: s[k] for k in ("release", "run", "seed", "manifest_sha256", "guide")}
    assert all(l[k] == v for k, v in source.items())
    assert l["signals_sha256"] == digests["rail_signals.json"]
    assert s["shots"] == l["shots"] == N and s["seed_counts"] != l["seed_counts"]
    result = {}
    for h in "PQ":
        z = s["panels"][h]
        assert np.flatnonzero(np.array(z["held"])[:, 2] == 0).tolist() == [0]
        direct = np.array([sum(n for b, n in row if b == 0) for row in z["trials"]]) / N
        lag = np.array(l["panels"][h]) / N
        assert direct.shape == (11,) and lag.shape == (11, 1024)
        result[h] = {
            **survey(lag[0], direct, lag),
            "reset": intervals(lag[0], direct, lag),
        }
    return {
        "scope": "2a to 2b. Stationary replay of disjoint G calibration and query cohorts. Independent private panels. One registered return as unit. No inter-instrument trigger transfer.",
        "source": source,
        "inputs": digests,
        "shots": N,
        "rate_error": EPS,
        "failure_upper": 2 * (2 * 11 * 1024 + 22) * exp(-2 * N * (EPS - 1e-9) ** 2),
        "panels": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
