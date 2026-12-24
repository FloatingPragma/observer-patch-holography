"""Net transfers at cuts. Resolve which random meter changes reach the next choice."""

import argparse
from collections import Counter
import json
from math import log
from pathlib import Path

import numpy as np

from ...unison_loom import balance
from ..electric_response.records import Panel
from .read import delivery
from .run import ARMS, BOUNDARY, HANDS


def measure(cuts, regions, delta, residuals):
    """Regions sum homes. Cuts sum inward transfers with the same orientation."""
    current = delta @ regions.T
    weights = current @ cuts
    values = {
        key: float(-np.sum(current * (residual @ regions.T)) / 3)
        for key, residual in residuals.items()
    }
    return dict(
        **values,
        variance=float(np.sum(weights**2) / 3),
        exposures=int(current.size),
        edges=int(len(delta) * np.sum(cuts**2)),
    )


def log_e(score, variance):
    return (score**2 / (1 + variance) - log(1 + variance)) / 2


def next_contrast(p, z, B):
    """The earlier transfer is known before revealing either new opening."""
    v = 3 * (1 + (13 / 25) * np.sum(B**2, axis=1))
    base = p.close[:-1] / 3 + (p.opening[:-1] - z[:-1] @ B.T) / v
    alt = np.tanh(base)
    shift = np.tanh(base + p.flux[:-1] / v)
    observed = p.contrast[1:]
    log_ratio = (alt - shift) * (2 * observed + alt + shift) / 6
    result = {}
    for name, tag in (("vacancy", -1), ("double", 1)):
        mask = (p.mark[:-1] == tag) & (p.flux[:-1] != 0)
        result[name] = dict(
            moves=int(mask.sum()), log_ratio=float(log_ratio[mask].sum())
        )
    return result


def observe(info, tape, signs, paired):
    D, _, flow, q, delta, _, opening, closing, z, B = balance.observations(
        info, tape, signs
    )
    # Discard the last write as predictor. Never condition on a later stop.
    residuals = dict(
        opening=opening[:-1] @ D.T - q[:-1],
        closing=closing[:-1] @ D.T - q[1:],
        following=opening[1:] @ D.T - q[1:],
    )
    home = np.eye(len(D))
    stars = home.copy()
    stars[np.arange(len(D))[:, None], info["partners"]] = 1
    result = {}
    for label, regions in (("home", home), ("star", stars)):
        cuts = regions @ D
        np.testing.assert_array_equal(flow @ cuts.T, delta @ regions.T)
        result[label] = measure(cuts, regions, delta[1:], residuals)
    if paired:
        result.update(next_contrast(Panel(info, tape, signs), z, B))
    return result


def totals(rows):
    for arm in ARMS:
        for unit in ("home", "star", "vacancy", "double"):
            combined = Counter()
            for name, row in rows.items():
                if name.endswith("-" + arm) and unit in row:
                    combined.update(row[unit])
            if not combined:
                continue
            if "moves" in combined:
                print(arm, unit, combined["moves"], combined["log_ratio"])
                continue
            for key in ("opening", "closing", "following"):
                s = combined[key]
                print(
                    arm,
                    unit,
                    key,
                    combined["exposures"],
                    combined["edges"],
                    s,
                    s / combined["edges"],
                    log_e(s, combined["variance"]),
                )


def read(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    rows = {}
    for level, seed in BOUNDARY:
        for arm in ARMS:
            records = []
            for hand in HANDS:
                name = f"L{level}-{seed}-{hand}-{arm}"
                row = ledger[name]
                data = delivery(root / "records" / name, row, level, seed)
                records.append(
                    (
                        row["files"]["home.json"],
                        row["files"]["pass.npz"],
                        observe(*data, paired=arm == "pair"),
                    )
                )
            if records[0] != records[1]:
                raise ValueError("Unmatched transfer records")
            rows[f"L{level}-{seed}-{arm}"] = records[0][2]
    if len(ledger) != len(rows) * len(HANDS):
        raise ValueError("Unexpected booking")
    totals(rows)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    output = read(args.root)
    (args.root / "report.json").write_bytes(
        (json.dumps(output, indent=2, allow_nan=False) + "\n").encode()
    )
