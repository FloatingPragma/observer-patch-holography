"""All five-receiver tests of first-delivery dimensions on complete v5 spheres."""

import argparse
import json
from collections import Counter
from hashlib import file_digest
from itertools import permutations, product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE.parents[3] / "cloud" / "receipts"
CAMPAIGN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
JOB = "20261216-v5-r13952-02"
DEFAULT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam v5") / JOB / "observations"
)
DELTA = np.array(list(product((-1, 0, 1), repeat=3)), np.int32)
X = np.array([8, 20, 24])
Y = np.array([18, 6, 2])
INF = 100000
SLOPE = (0, 1, 2, 4)


def checked(file, sha):
    with file.open("rb") as fh:
        if file_digest(fh, "sha256").hexdigest() != sha:
            raise ValueError(file)
    return file


def load(root, level):
    idx = json.loads(checked(RECEIPTS / "campaign.json", CAMPAIGN).read_bytes())
    label = f"level{level}"
    card = idx["runs"][label]
    doc = json.loads(checked(RECEIPTS / card["manifest"], card["sha256"]).read_bytes())
    assert (doc["job"], doc["level"], doc["seed"], doc["shot"], doc["passes"]) == (
        JOB,
        level,
        2026120113,
        0,
        1,
    )
    filename = f"{label}/{label}-seed2026120113.npz"
    sha = doc["files"][filename]["sha256"]
    with np.load(checked(root / filename, sha)) as file:
        assert int(file["level"]) == level
        book = file["first_receipts"]
    n = 20 * 4**level
    assert book.shape == (n, n) and book.dtype == np.uint16
    d = (book >> 4).astype(np.int16)
    d[book == 65535] = -1
    assert np.array_equal(d, d.T)
    assert np.array_equal(d == 0, np.eye(n, dtype=bool))
    assert np.all((((book >> 2) & 3) == ((book.diagonal() >> 2) & 3)) | (d < 0))
    return (
        {"level": level, "manifest_sha256": card["sha256"], "file_sha256": sha},
        d,
        (book & 3).astype(np.uint8),
    )


def signs(high, D):
    # Each column is one B, each row a ternary pattern of arrival differences.
    w = DELTA + 1
    losses = D - high
    caps = np.where(
        w[:, :, None] == 2,
        losses[:, None, :],
        np.where(w[:, :, None] == 1, 2 * losses[:, None, :], INF),
    )
    positive = np.min(caps, axis=0).sum(axis=0) < 2 * D
    negative = np.zeros((3, len(D)), dtype=bool)
    for neg in range(3):

        def bounds(p, neg=neg):
            out = np.full((len(SLOPE), len(D)), INF, dtype=np.int32)
            for n, s in enumerate(SLOPE):
                mask = (w[:, p] > 0) & (2 * w[:, neg] == s * w[:, p])
                if mask.any():
                    out[n] = np.min(caps[mask, p], axis=0)
            return out

        j, k = (neg + 1) % 3, (neg + 2) % 3
        left, right = bounds(j), bounds(k)
        sigma = np.add.outer(SLOPE, SLOPE) - 2
        rhs = 2 * D - left[:, None] - right[None, :]
        lb = np.maximum(
            0, (rhs[sigma > 0] * (12 // sigma[sigma > 0])[:, None]).max(axis=0)
        )
        ub = (rhs[sigma < 0] * (12 // sigma[sigma < 0])[:, None]).min(axis=0)
        negative[neg] = (lb > ub) | (rhs[sigma == 0] > 0).any(axis=0)
    return positive, negative


def panel(d, c, a):
    r = d[c]
    assert np.array_equal(d[np.ix_(a, a)], 2 - 2 * np.eye(3, dtype=int))
    z = d[a] - r
    far = np.flatnonzero((z == -1).all(axis=0))
    if not len(far):
        return None
    good = np.flatnonzero(r >= 1)
    assert np.all(d[np.ix_(a, good)] >= 0)
    assert np.all(np.abs(z[:, good]) <= 1) and np.all(z[:, good].min(axis=0) == -1)
    codes = np.array([9, 3, 1], np.int32) @ (z[:, good] + 1)
    order = np.argsort(codes, kind="stable")
    labels, start = np.unique(codes[order], return_index=True)
    owners = good[order]
    D = r[far].astype(np.int32)
    high = np.full((27, len(far)), -INF, np.int32)
    held = {}
    failure = np.zeros(len(far), dtype=bool)
    # First-delivery comparisons with B for every common origin.
    for t, origins in zip(labels, np.split(owners, start[1:]), strict=True):
        h = r[origins]
        b = d[np.ix_(far, origins)]
        assert np.all(b >= 0)
        dif = h - b
        high[t] = dif.max(axis=1)
        assert np.all(high[t] <= D - 1 - DELTA[t].max())
        assert np.all((h + b).min(axis=1) >= D)
        q = D + dif.min(axis=1)
        assert np.all(q >= 2)
        if DELTA[t].max() <= 0:
            failure |= q < (3 if (DELTA[t] == -1).sum() == 1 else 4)
        if t in X or t in Y:
            held[t] = int(origins[h.argmax()])
    return far, D, high, held, failure, len(good) + 1


def sum_chart(d, c, a, b):
    """Construct and verify a sum-norm realization in three coordinates when possible."""
    owners = np.flatnonzero(d[c] >= 1)
    r = d[c, owners].astype(np.int32)
    z = d[np.ix_(a, owners)] - r
    early = z == -1
    mid = (z == 0).sum(axis=0)
    mask = np.array([1, 2, 4]) @ early
    D = int(d[c, b])
    q = r + D - d[b, owners]
    v = 2 * early.sum(axis=0) + mid
    assert np.all(v <= 2 * r)
    if np.any(q < v):
        return None
    lo = np.array([max(2, (q - mid)[mask == 1 << i].max(initial=2)) for i in range(3)])
    hi = np.array(
        [2 * D - (q - mid)[mask == 7 - (1 << i)].max(initial=0) for i in range(3)]
    )
    if lo.sum() > 2 * D or hi.sum() < 2 * D or np.any(lo > hi):
        return None
    fixed = (z.max(axis=0) <= 0) & (q < 2 * r)
    limits = {
        m: int((q - v + 2)[fixed & (mask == m)].min()) for m in np.unique(mask[fixed])
    }
    for order in permutations(range(3)):
        perm = list(order)
        upper = hi.copy()
        for m, limit in limits.items():
            j = next(j for j in order if m & (1 << j))
            upper[j] = min(upper[j], limit)
        lower = np.maximum.accumulate(lo[perm])
        ceiling = np.minimum.accumulate(upper[perm][::-1])[::-1]
        if np.any(lower > ceiling) or not lower.sum() <= 2 * D <= ceiling.sum():
            continue
        extra = 2 * D - lower.sum()
        for j in (2, 1, 0):
            m = min(extra, ceiling[j] - lower[j])
            lower[j] += m
            extra -= m
        assert not extra
        cap = np.empty(3, np.int32)
        cap[perm] = lower
        u = (1 - z).copy()
        left = q - v
        for j in order:
            add = early[j] * np.minimum(left, cap[j] - 2)
            u[j] += add
            left -= add
        assert not left.any()
        late = (z == 1).any(axis=0)
        idx = np.where(
            late, z.argmax(axis=0), np.array(order)[early[perm].argmax(axis=0)]
        )
        u[idx, np.arange(len(idx))] += np.where(late, -1, 1) * (2 * r - q)
        assert np.array_equal(abs(u).sum(axis=0), 2 * r)
        assert np.array_equal(abs(u - cap[:, None]).sum(axis=0), 2 * d[b, owners])
        for j in range(3):
            assert np.array_equal(abs(u[j] - 2) - abs(u[j]) + 2 * r, 2 * (z[j] + r))
        return cap.tolist()
    return None


def check_seven(d, c, a, far, i, x, y):
    # Pair chosen before consulting B or the X-Y entry. Build every 7 by 7 chart.
    idx = np.array([c, a[i], a[(i + 1) % 3], a[(i + 2) % 3], -1, x, y])
    ids = np.broadcast_to(idx, (len(far), 7)).copy()
    ids[:, 4] = far
    data = d[ids[:, :, None], ids[:, None, :]].astype(np.int32)
    D = data[:, 0, 4]
    r, t = map(int, d[c, [x, y]])
    u, v = data[:, 4, 5], data[:, 4, 6]
    gap = int(d[x, y])
    assert gap > 0 and np.all(gap <= u + v) and gap <= r + t
    assert r >= 1 and t >= 2
    partial = np.minimum(r + t, u + v)
    for ell, exclude in [
        (partial, partial < r + t),
        (np.full(len(far), gap), np.full(len(far), gap < r + t)),
    ]:
        pts = np.zeros((len(far), 7, 4), dtype=np.int32)
        pts[:, 1:4] = [[1, -1, 1, 1], [1, 1, -1, 1], [1, 1, 1, -1]]
        pts[:, 4] = np.column_stack((D, t - v, D - 2, D - 2))
        pts[:, 5, 0] = D - u
        pts[:, 5, 1] = t - ell
        pts[:, 5, 2:] = r
        pts[:, 6, 0] = D - v
        pts[:, 6, 1:] = [t, t - 2, t - 2]
        pts[~exclude, :, 3] = 0
        target = data.copy()
        target[:, 5, 6] = target[:, 6, 5] = ell
        assert np.array_equal(
            abs(pts[:, :, None] - pts[:, None, :]).max(axis=3), target
        )
    return gap, partial


def run(root, level):
    info, d, port = load(root, level)
    counts = Counter()
    examples = {}
    flexible = []
    for c, rc in enumerate(d):
        a = np.flatnonzero(rc == 1)
        if len(a) != 3:
            continue
        a = a[np.argsort(port[c, a])]
        assert np.array_equal(port[c, a], np.arange(3))
        counts["trivalent_centres"] += 1
        data = panel(d, c, a)
        if data is None:
            continue
        far, D, high, held, failure, n = data
        counts["eligible_centres"] += 1
        counts["panels"] += len(far)
        counts["origins_with_multiplicity"] += n * len(far)
        classic = np.max(2 * high[X] + high[Y], axis=0) > D
        pos, neg = signs(high, D)
        direct = (high[X] + high[Y]).max(axis=0) > 0
        counts["shortcut_lower"] += int(direct.sum())
        four = direct | (pos & neg.all(axis=0))
        assert np.all(four | ~classic)
        first = next(i for i in range(3) if X[i] in held and Y[i] in held)
        x, y = held[X[first]], held[Y[first]]
        gap, partial = check_seven(d, c, a, far, first, x, y)
        margin = 2 * (rc[x] - d[far, x]) + rc[y] - d[far, y] - D
        total = int(rc[x] + rc[y])
        short = partial < total
        assert np.all((margin <= 0) | short)
        assert np.all(~short | four)
        kind = "direct_four" if gap < total else "direct_three"
        counts[kind + "_centres"] += 1
        counts[kind + "_panels"] += len(far)
        counts["repeated_anchor"] += int(x in a)
        counts["repeated_anchor_panels"] += int(x in a) * len(far)
        counts["classic_held"] += int((margin > 0).sum())
        counts["before_direct_four"] += int(short.sum())
        counts["before_direct_three"] += int((~short).sum())
        counts["changed_by_direct"] += int((~short).sum()) * int(gap < total)
        for tag, hit in (
            ("changed", ~short & (gap < total)),
            ("sharp_three", ~short & (gap == total)),
            ("anticipated", short),
        ):
            if tag not in examples and hit.any() and x not in a:
                b = int(far[hit.argmax()])
                examples[tag] = {
                    "panel": list(map(int, [c, *a, b])),
                    "pair": [x, y],
                    "readings": d[np.ix_([x, y], [c, *a, b])].tolist(),
                    "direct": gap,
                }
        counts["classic"] += int(classic.sum())
        counts["positive_cone_excluded"] += int(pos.sum())
        counts["negative_cones_excluded"] += int(neg.all(axis=0).sum())
        counts["four_lower"] += int(four.sum())
        counts["four_upper_failed"] += int(failure.sum())
        counts["exact_four"] += int((four & ~failure).sum())
        counts["centres_exact_some"] += int((four & ~failure).any())
        counts["centres_exact_all"] += int((four & ~failure).all())
        for idx in np.flatnonzero(~four):
            b = int(far[idx])
            cap = sum_chart(d, c, a, b)
            flexible.append([c, b, cap])
            cls = "three" if cap else "unresolved"
            counts[cls] += 1
            if cls not in examples:
                examples[cls] = {"panel": list(map(int, [c, *a, b])), "sum_chart": cap}
        if "fixed" not in examples:
            j = int(D.argmax())
            b = far[j]
            example = {
                "panel": list(map(int, [c, *a, b])),
                "D": int(D[j]),
                "classic": bool(classic[j]),
                "four_lower": bool(four[j]),
                "four_upper": bool(not failure[j]),
            }
            example["pair"] = [int(x), int(y)]
            example["readings"] = d[np.ix_([x, y], [c, *a, b])].tolist()
            example["margin"] = int(margin[j])
            example["direct"] = gap
            examples["fixed"] = example
    assert (
        counts["exact_four"] + counts["three"] + counts["unresolved"]
        == counts["panels"]
    )
    assert not counts["four_upper_failed"]
    assert (
        counts["before_direct_four"] + counts["changed_by_direct"]
        == counts["direct_four_panels"]
    )
    return {
        **info,
        "totals": dict(counts),
        "examples": examples,
        "three_or_unresolved": flexible,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=DEFAULT)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = {"campaign_sha256": CAMPAIGN, "levels": []}
    for j in range(1, 5):
        row = run(args.root, j)
        result["levels"].append(row)
        print(j, row["totals"], flush=True)
    raw = json.dumps(result, indent=2) + "\n"
    if args.write:
        (HERE / "results.json").write_text(raw)
    elif raw != (HERE / "results.json").read_text():
        raise ValueError("receipt mismatch")
