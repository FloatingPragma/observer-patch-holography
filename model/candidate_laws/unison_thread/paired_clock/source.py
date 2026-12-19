"""Reconstruct electrical changes and test which records are sensitive to the remote cut."""

import json
import sys
from pathlib import Path
import numpy as np
from ..radial import project
from . import receipt, score, settle as s


def difference(a, b):
    return float(np.max(abs(a - b), initial=0))


def basis(info, edges):
    def low(test):
        v, lam, pairs, _, _, mult, *_ = project.frame(info, check=test)
        if mult[0] != 3:
            raise ValueError("wrong band")
        np.testing.assert_array_equal(pairs, edges)
        a, b = pairs.T
        return (v[a, :3] - v[b, :3]) / np.sqrt(lam[:3])

    g = low(False)
    np.testing.assert_allclose(g.T @ g, np.eye(3), atol=1e-10)
    alt = low(True)
    if np.linalg.norm(alt - g @ (g.T @ alt)) > 1e-9:
        raise ArithmeticError("band mismatch")
    return g


def one(level, root):
    keys = [f"L{level}-{a}" for a in ("pp", "pm")]
    panels = [receipt.delivery(k, root, reveal=True) for k in keys]
    records = [receipt.observe(k, *p[:2]) for k, p in zip(keys, panels, strict=True)]
    pairs, _, cuts, _, paths = s.layout(level)
    g = basis(panels[0][0], pairs)
    y = np.array([x[1][0] @ g for x in records])
    x = y[1] - y[0]
    gap = np.linalg.norm(x)
    direction = g @ (x / gap)
    transfer = records[1][1][0] - records[0][1][0]
    np.testing.assert_array_equal(transfer, -2 * cuts[1])
    measurements = {}
    for key, (_, tape, _), (_, gain, _) in zip(keys, panels, records, strict=True):
        total = np.cumsum(gain[: s.END], axis=0)
        use = total @ g
        changes = (total - total[0]) @ direction
        pre = (tape["lo"][1 : s.END + 1] + tape["hi"][1 : s.END + 1]) / 2
        cap = pre @ direction - changes
        after = tape["close"][: s.END] @ direction - changes
        expected = gain[0] @ direction
        sigma = np.sqrt(3 / s.END)
        measurements[key] = dict(
            first_cost=float(np.linalg.norm(use[0]) ** 2 / 12),
            mean_total_cost=float(np.mean(np.sum(use**2, axis=1)) / 12),
            expected=float(expected),
            reading=float(cap.mean()),
            se=float(sigma),
            error=float((cap.mean() - expected) / sigma),
            closing=float(after.mean()),
        )
    (_, a, h), (_, b, k) = panels
    np.testing.assert_array_equal(records[0][0], records[1][0])
    np.testing.assert_array_equal(records[0][1][1 : s.END], records[1][1][1 : s.END])
    np.testing.assert_array_equal(a["lab"][: s.END], b["lab"][: s.END])
    stamps = [score.load(key) for key in keys]
    rows, c1, sign1 = stamps[0]
    _, c2, sign2 = stamps[1]
    readings = {
        tag: difference(b[tag][1 : s.END + 1] - a[tag][1 : s.END + 1], transfer)
        for tag in ("lo", "hi")
    }
    readings["close"] = difference(b["close"][: s.END] - a["close"][: s.END], transfer)
    readings["loop"] = difference(b["rate"][: s.END], a["rate"][: s.END])
    readings["hand_coefficient_l1"] = float(np.max(np.sum(abs(c1 - c2), axis=1)))
    if max(readings.values()) > 1e-7:
        raise ArithmeticError("matched record mismatch")
    probe_homes = np.array(paths).ravel()
    if np.any(np.isin(pairs[transfer != 0], probe_homes)):
        raise ValueError("clock touches changed cut")
    examples = []
    for i in np.flatnonzero((rows[:, 1] == 0) & (rows[:, 0] == 0)):
        # Paired answers in the first receiver's copy, sourced at 0 and 3.
        j = i + 1
        if not (rows[j, 0] == 1 and rows[j, 1] == 0):
            raise ValueError("wrong pair")
        examples.append(
            [
                int(v)
                for v in (
                    rows[i, 4],
                    rows[j, 4],
                    rows[j, 5],
                    rows[i, 5],
                    sign1[i],
                    sign1[j],
                )
            ]
        )
    return dict(
        paths=len(paths),
        levels=measurements,
        source_distance=float(gap),
        paired_errors=readings,
        changed_signs=int(np.count_nonzero(sign1 != sign2)),
        other_active_changes=int(np.count_nonzero(h[: s.END] != k[: s.END])),
        example=examples,
    )


def report(root):
    return {str(level): one(level, root) for level in (2, 3)}


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
