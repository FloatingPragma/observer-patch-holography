"""One pulse per booking. Can a fixed payment for each disappearing pair suffice?"""

import argparse
from collections import Counter
import json
from math import sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.stats import chi2

from . import work_packets
from .read import delivery
from .work import QUIET, WorkPanel


def amounts(f, meter):
    return (2 * f * meter + f**2).sum(axis=1) / 12


def read_panel(p):
    # Active writes from three onward. No applied pulse in either meter here.
    g = p.flux[2:]
    if len(g) == 0:
        return np.empty((0, 3)), {}
    cost = amounts(g, p.close[1:-1])
    variance = np.sum(g**2, axis=1) / 12
    odd = p.odd[2:]
    loss = (g != 0) & ~odd
    count = loss.sum(axis=1)
    groups = {
        "vacancy": odd & (p.mark[2:] == -1),
        "double": odd & (p.mark[2:] == 1),
        "loss": loss,
    }
    detail = {}
    for key, sel in groups.items():
        f = g * sel
        independent = amounts(f, p.close[1:-1])
        used = amounts(f, p.opening[2:])
        correction = (
            int(np.sum((f != 0) & (f * p.opening[2:] + 1 > 0))) if key != "loss" else 0
        )
        detail[key] = dict(
            moves=int(np.sum(f**2)),
            previous=float(independent.sum()),
            opening=float(used.sum()),
            hits=correction,
        )
    np.testing.assert_allclose(
        sum(r["previous"] for r in detail.values()), cost.sum(), atol=1.0e-10
    )
    return np.column_stack((count, cost, variance)), detail


def compact(data):
    count, y, v = data.T
    result = dict(
        writes=len(v),
        moves=int(round(12 * v.sum())),
        pairs=int(count.sum()),
        work=float(y.sum()),
        variance=float(v.sum()),
    )
    if np.any(count):
        if not np.all((count > 0) & (v > 0)):
            raise ValueError("Mixed comparison groups")
        result.update(
            xx=float((count**2 / v).sum()),
            xy=float((count * y / v).sum()),
            yy=float((y**2 / v).sum()),
        )
    return result


def estimate(rows):
    summed = {}
    for r in rows.values():
        for key, d in r.items():
            summed.setdefault(key, Counter()).update(d)
    z = NormalDist().inv_cdf(0.9995)
    for k in ("continuing", "ending"):
        row = summed[k]
        width = z * sqrt(row["variance"])
        row.update(lower=row["work"] - width, upper=row["work"] + width)
    row = summed["ending"]
    price = row["xy"] / row["xx"]
    residual = row["yy"] - row["xy"] * price
    df = row["writes"] - 1
    row.update(price=price, residual=residual, df=df, p=float(chi2.sf(residual, df)))
    return {k: dict(row) for k, row in summed.items()}


def read(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    rows = {}
    for k, (level, seed) in enumerate(b for b in QUIET if b[0] == 2):
        arm = "positive" if k % 2 == 0 else "negative"
        results = []
        for hand in ("spindle", "loom"):
            name = f"L{level}-{seed}-{hand}-{arm}"
            data = delivery(
                root / "records" / name,
                ledger[name],
                level,
                seed,
                receive=work_packets.receive,
            )
            results.append(read_panel(WorkPanel(*data)))
        np.testing.assert_array_equal(results[0][0], results[1][0])
        if results[0][1] != results[1][1]:
            raise ValueError("Different source payments")
        values, detail = results[0]
        keep = values[:, 0] == 0
        rows[f"L{level}-{seed}-{arm}"] = dict(
            continuing=compact(values[keep]), ending=compact(values[~keep]), **detail
        )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = read(args.root)
    print(json.dumps(estimate(rows), indent=2, allow_nan=False))
    args.output.write_bytes(
        (json.dumps(rows, indent=2, allow_nan=False) + "\n").encode()
    )
