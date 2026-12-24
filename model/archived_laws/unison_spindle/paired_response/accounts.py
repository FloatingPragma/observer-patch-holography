"""One pulse per booking. Can a fixed payment for each disappearing pair suffice?"""

import argparse
from collections import Counter
import json
from math import sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.stats import chi2

from ...unison_loom import balance
from . import work_packets
from .read import delivery
from .work import QUIET, WorkPanel


def amounts(f, meter):
    return (2 * f * meter + f**2).sum(axis=1) / 12


def after(g, closing, z, B):
    """Undo the loop kick on the following close before charging the unit."""
    loop = g @ B
    work = (np.sum(g * closing, axis=1) + np.sum(loop * z, axis=1)) / 6 - np.sum(
        g**2, axis=1
    ) / 12
    variance = (np.sum(g**2, axis=1) + (13 / 25) * np.sum(loop**2, axis=1)) / 12
    return work, variance


def read_panel(p):
    # Active writes from three onward. No applied pulse in either meter here.
    g = p.flux[2:]
    if len(g) == 0:
        return np.empty((0, 7)), {}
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
    *_, z, B = balance.observations(p.info, p.tape, p.signs)
    post, post_var = after(g, p.close[2:], z[2:], B)
    midpoint = np.sum(g * (p.close[1:-1] + p.close[2:]), axis=1) / 12
    return (
        np.column_stack(
            (count, cost, variance, post, post_var, midpoint, variance / 2)
        ),
        detail,
    )


def compact(data, offset=1):
    count, y, v = data[:, [0, offset, offset + 1]].T
    result = dict(
        writes=len(v),
        moves=int(round(12 * data[:, 2].sum())),
        pairs=int(count.sum()),
        work=float(y.sum()),
        variance=float(v.sum()),
    )
    if offset != 5 and np.any(count):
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
    for k in (
        "continuing",
        "ending",
        "post_continuing",
        "post_ending",
        "mid_continuing",
        "mid_ending",
    ):
        row = summed[k]
        width = z * sqrt(row["variance"])
        row.update(lower=row["work"] - width, upper=row["work"] + width)
    for k in ("ending", "post_ending"):
        row = summed[k]
        price = row["xy"] / row["xx"]
        residual = row["yy"] - row["xy"] * price
        df = row["writes"] - 1
        row.update(
            price=price, residual=residual, df=df, p=float(chi2.sf(residual, df))
        )
    return {k: dict(row) for k, row in summed.items()}


def summarize_panel(p):
    values, detail = read_panel(p)
    keep = values[:, 0] == 0
    for group, mask in (("continuing", keep), ("ending", ~keep)):
        part = values[mask]
        detail[group] = compact(part)
        detail["post_" + group] = compact(part, 3)
        mid = compact(part, 5)
        # Adjacent midpoint terms reuse an endpoint. Recompute the
        # variance of the pooled projection before dropping write order.
        f = np.where(mask[:, None], p.flux[2:], 0)
        mid["variance"] += float(np.sum(f[1:] * f[:-1]) / 24)
        detail["mid_" + group] = mid
    return detail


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
            results.append(summarize_panel(WorkPanel(*data)))
        if results[0] != results[1]:
            raise ValueError("Different source payments")
        rows[f"L{level}-{seed}-{arm}"] = results[0]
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
