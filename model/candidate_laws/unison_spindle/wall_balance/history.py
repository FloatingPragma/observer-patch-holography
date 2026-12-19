"""Disjoint changes in wall power at fixed origin labels, with simultaneous intervals."""

import json

import numpy as np
from scipy.stats import ncx2, chi2

from . import power


def endpoint(scores, df, tail, upper):
    left = np.zeros_like(scores)
    right = 4 * (scores + df + 100)
    if np.any(ncx2.cdf(scores, df, right) > tail):
        raise ValueError("power beyond bracket")
    for _ in range(50):
        mid = (left + right) * 0.5
        small = (
            ncx2.cdf(scores, df, mid) > tail
            if upper
            else ncx2.sf(scores, df, mid) < tail
        )
        left = np.where(small, mid, left)
        right = np.where(small, right, mid)
    return right if upper else left


def blocks(raw, starts, widths, scales, tail):
    cum = np.vstack([np.zeros(2), np.cumsum(raw, axis=0)])
    scores = cum[starts + widths] - cum[starts]
    df = widths[:, None] * np.array([3, 5])
    if np.any(chi2.cdf(scores, df) < tail):
        raise ArithmeticError("anomalously low blank")
    intervals = np.array(
        [endpoint(scores, df, tail, b) @ (1.5 * scales) / widths for b in [False, True]]
    ).T
    return [
        dict(first=int(i + 1), last=int(i + d), score=s.tolist(), interval=x.tolist())
        for i, d, s, x in zip(starts, widths, scores, intervals, strict=True)
    ]


def bounds(a, b):
    return [b["interval"][0] - a["interval"][1], b["interval"][1] - a["interval"][0]]


def widths(n):
    return [2**j for j in range(n.bit_length()) if 2 ** (j + 1) <= n]


def pairs(sorted_rows):
    best = {}
    index = 0
    for group in sorted_rows:
        small = large = group[0]
        for b in group[1:]:
            for name, ref, s in [("increase", small, 1), ("decrease", large, -1)]:
                interval = bounds(ref, b)
                value = s * (interval[0] if s == 1 else interval[1])
                if name not in best or value > best[name]["lower"]:
                    best[name] = dict(lower=value, change=interval, early=ref, late=b)
            if b["interval"][1] < small["interval"][1]:
                small = b
            if b["interval"][0] > large["interval"][0]:
                large = b
        index += len(group)
    return dict(endpoints=index, **best)


def run():
    table = json.loads((power.HERE / "power.json").read_bytes())
    sizes = {
        key: r["bands"]["2"]["raw"]["labels"]
        for g in table["panels"].values()
        for key, r in g["cases"].items()
    }
    count = sum(n // w for n in sizes.values() for w in widths(n))
    thirds = 0.01 / (len(sizes) * 2 * 2 * 2)
    dyadic = 0.01 / (count * 2 * 2)
    rows = {}
    for panel in power.PINS:
        for key, info, tape, *_ in power.receipts(panel):
            cal, a, b, _ = power.projected(info, tape)
            scales = np.array(cal["mean_square"])
            sq = (a + b) ** 2 / 6
            raw = np.column_stack([sq[:, :3].sum(1), sq[:, 3:].sum(1)])
            n = sizes[key]
            if n != len(raw):
                raise ValueError("different readings")
            w = n // 3
            lo, hi = blocks(raw, np.array([0, n - w]), np.array([w, w]), scales, thirds)
            chunks = [np.arange(0, n - d + 1, d) for d in widths(n)]
            starts = np.concatenate(chunks)
            ds = np.concatenate([np.full(len(c), c[1]) for c in chunks])
            table_blocks = blocks(raw, starts, ds, scales, dyadic)
            cursor = 0
            by_width = []
            for c in chunks:
                by_width.append(table_blocks[cursor : cursor + len(c)])
                cursor += len(c)
            best = pairs(by_width)
            rows[key] = dict(
                labels=n,
                thirds=dict(early=lo, late=hi, change=bounds(lo, hi)),
                blocks=best,
            )
            print(
                key,
                rows[key]["thirds"]["change"],
                *(best[k]["lower"] for k in ("increase", "decrease")),
                flush=True,
            )
    return dict(
        pins=power.PINS,
        thirds_tail=thirds,
        dyadic_tail=dyadic,
        blocks=count,
        cases=rows,
    )


if __name__ == "__main__":
    (power.HERE / "history.json").write_text(
        json.dumps(run(), indent=2, allow_nan=False) + "\n"
    )
