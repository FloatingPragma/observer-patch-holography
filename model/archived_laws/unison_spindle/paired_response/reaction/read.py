"""Infer a range of prices without reading a price, seed or simulator state."""

import argparse
from functools import partial
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr, ndtri

from ....unison_loom import balance
from .. import work_packets
from ..read import delivery
from .rule import BOOKINGS, PRICES, Reaction, contacts


def interval(kind, signed_o, signed_z, moved):
    """For positive signed contrast, move iff kind * price < boundary."""
    use = signed_z > 0
    if np.any(~use & moved):
        raise ValueError("Move against contrast")
    rank = math.log(2) + log_ndtr(-signed_z[use] / math.sqrt(3))
    boundary = (-3 * rank - 1 - signed_o[use]) / 6
    limits = kind * boundary
    lower = moved[use] if kind == -1 else ~moved[use]
    return [
        float(limits[lower].max()) if lower.any() else None,
        float(limits[~lower].min()) if (~lower).any() else None,
    ]


def intersection(ranges):
    lower, upper = zip(*ranges, strict=True)
    lo = max((x for x in lower if x is not None), default=None)
    hi = min((x for x in upper if x is not None), default=None)
    if lo is not None and hi is not None and lo >= hi:
        raise ValueError("Empty price range")
    return [lo, hi]


def log_scores(kind, signed_o, moved):
    """Give forecasts for both settings and both controls before unmasking."""
    scores = {}
    for label, price in PRICES.items():
        for name, gain in (("normal", 1), ("off", 0), ("reversed", -1)):
            logp = (
                -math.log(2) - np.maximum(0, 1 + gain * signed_o + 6 * kind * price) / 3
            )
            scores[label + "_" + name] = float(
                np.where(moved, logp, np.log1p(-np.exp(logp))).sum()
            )
    return scores


def check_meter(g, c, z, B):
    """Use only the two closes and rates. A first write has no previous close."""
    w = g.copy()
    w[:1] = 0
    # Each close enters once in each direction except at the ends.
    loop = w @ B
    total = np.sum(w[1:] * np.diff(c, axis=0)) + np.sum(loop * z)
    diff = np.diff(w, axis=0, append=np.zeros_like(w[:1]))
    variance = 3 * np.sum(diff**2) + (39 / 25) * np.sum(loop**2)
    return dict(count=int(np.sum(w**2)), total=float(total), variance=float(variance))


def measure(info, tape, signs):
    """Both prices are candidates. No setting or metadata enters this read."""
    s, h, f, last = contacts(info)
    _, _, flux, _, _, _, o, c, z, B = balance.observations(info, tape, signs)
    if not np.array_equal(f, flux):
        raise ValueError("Inconsistent transfers")
    contrast = (tape["lo"] - tape["hi"]) / 2
    record = dict(
        writes=len(f),
        expired=int(np.sum((last != 0) & (h != 1))),
        pending=int(np.sum((h[-1:] == -1) & (f[-1:] != 0))),
    )
    for tag, kind in (("loss", -1), ("creation", 1)):
        sel = h == kind
        signed_o = s[sel] * o[sel]
        moved = f[sel] != 0
        record[tag] = dict(
            offers=int(sel.sum()),
            moves=int(moved.sum()),
            limits=interval(kind, signed_o, s[sel] * contrast[sel], moved),
            scores=log_scores(kind, signed_o, moved),
            meter=check_meter(f * sel, c, z, B),
        )
    if (
        record["loss"]["moves"]
        != record["pending"] + record["expired"] + record["creation"]["offers"]
    ):
        raise ValueError("Missing or repeated offer")
    return record


def combine(rows):
    results = {}
    for label in PRICES:
        records = [v for k, v in rows.items() if k.endswith("-" + label)]
        table = {
            k: sum(r[k] for r in records) for k in ("writes", "expired", "pending")
        }
        for tag in ("loss", "creation"):
            values = [r[tag] for r in records]
            sums = {
                k: sum(r["meter"][k] for r in values)
                for k in ("count", "variance", "total")
            }
            scores = {
                k: sum(r["scores"][k] for r in values) for k in values[0]["scores"]
            }
            against = (
                label + "_off",
                label + "_reversed",
                next(
                    k
                    for k in scores
                    if k.endswith("_normal") and k != label + "_normal"
                ),
            )
            n = sums["count"]
            err = ndtri(0.9995) * math.sqrt(sums["variance"])
            table[tag] = dict(
                offers=sum(r["offers"] for r in values),
                moves=sum(r["moves"] for r in values),
                limits=intersection(r["limits"] for r in values),
                advantage=[scores[label + "_normal"] - scores[k] for k in against],
                n=n,
                gain=[(sums["total"] + t * err) / n for t in (-1, 0, 1)] if n else None,
            )
        table["joint"] = intersection(
            [table[k]["limits"] for k in ("loss", "creation")]
        )
        results[label] = table
    return results


def read(root):
    path = root / "manifest.json"
    ledger = json.loads(path.read_bytes())
    rows, seen = {}, set()
    for level, seed in BOOKINGS:
        for label, price in PRICES.items():
            results = []
            for hand in ("spindle", "loom"):
                name = f"L{level}-{seed}-{hand}-{label}"
                seen.add(name)
                receiver = partial(work_packets.receive, reactions=Reaction(price))
                info, tape, signs = delivery(
                    root / "records" / name, ledger[name], level, seed, receive=receiver
                )
                for k in ("pair_price", "strict_repairs", "created_pairs"):
                    del info[k]
                results.append(measure(info, tape, signs))
            if results[0] != results[1]:
                raise ValueError("Different measurements on matched hands")
            rows[f"L{level}-{seed}-{label}"] = results[0]
    if seen != ledger.keys():
        raise ValueError("Unexpected booking")
    return {"manifest": sha256(path.read_bytes()).hexdigest(), "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    report = read(args.root)
    (args.root / "report.json").write_bytes(
        (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    )
    print(json.dumps(combine(report["rows"]), indent=2, allow_nan=False))
