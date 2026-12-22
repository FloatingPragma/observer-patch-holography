"""Retrospective decomposition of the source contrast across two calibrations."""

from collections import defaultdict
import json

import numpy as np

from . import source


def flight(a, stop):
    """Signed motion on each edge, indexed by home 0's launch and return labels."""
    low, high = source.r.chart()[0].pair.T
    order = a["lab"][2:stop, low]
    slot = (order == high[:, None]).argmax(-1)
    w = np.take_along_axis(a["word"][2:stop, low], slot[:, :, None], axis=-1)[:, :, 0]
    return w // 3 % 3 - w.astype(int) // 27


def paired(view=source.lab.VIEW):
    by_key = defaultdict(dict)
    for _, setting, row, a in source.packets(view):
        seed, band, q, s = setting
        if band == "ambient":
            continue
        marks = source.audit(setting, row, a)[0]
        by_key[seed, q, marks["x"]][band, s] = (
            marks,
            flight(a, row["controlled"]),
            a["close"],
            a["first"],
        )
    rows = []
    for (seed, q, x), g in by_key.items():

        def entry(b, s):
            return g[b, s][0]

        for s in (-1, 0, 1):
            low, high = g["low", s], g["high", s]
            np.testing.assert_array_equal(low[3], high[3])
            delta = high[2] - low[2]
            e = source.r.chart()[1][0, 16]
            source.check(
                0.056 < q * delta[1, e] < 0.0641 and np.count_nonzero(delta) == 1,
                "calibration",
            )
            if s or x < 0:
                np.testing.assert_array_equal(low[1], high[1])
                for k in ("x", "onward", "receipt", "duration"):
                    source.check(low[0][k] == high[0][k], "changed signed timing")
        if x < 0:
            continue

        def d(b, s):
            return entry(b, s)["duration"]

        def even(b):
            return (d(b, 1) + d(b, -1)) / 2 - d(b, 0)

        source.check(
            even("high") - even("low") == d("low", 0) - d("high", 0), "contrast"
        )
        residuals = []
        for b, s in (("low", -q), ("high", q)):
            f, z = g[b, s][1], g[b, 0][1]
            np.testing.assert_array_equal(f[0], z[0])
            different = [
                i + 3 for i, (a, v) in enumerate(zip(f, z)) if not np.array_equal(a, v)
            ]
            source.check(bool(different) or len(f) == len(z), "prefix")
            residuals.append(
                dict(
                    band=b,
                    s=s,
                    first=different[0] if different else None,
                    receipt=entry(b, s)["receipt"] - entry(b, 0)["receipt"],
                    elapsed=d(b, s) - d(b, 0),
                )
            )
        rows.append(
            dict(
                seed=seed,
                q=q,
                signed=[d("low", -q), d("low", q)],
                blank=[d("low", 0), d("high", 0)],
                equal_first=residuals,
            )
        )
    diff = [y["blank"][0] - y["blank"][1] for y in rows]
    comparisons = [c for y in rows for c in y["equal_first"]]
    return dict(
        matched_calibrations=3 * len(by_key),
        positive_requests=len(rows),
        blank_low_minus_high=source.counts(diff),
        equal_first=dict(
            n=len(comparisons),
            divergent=sum(c["first"] is not None for c in comparisons),
            receipt=source.counts([c["receipt"] for c in comparisons]),
            elapsed=source.counts([c["elapsed"] for c in comparisons]),
        ),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(paired(), indent=1))
