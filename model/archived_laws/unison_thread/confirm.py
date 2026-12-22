"""Fresh history check with separate count and conditional placement tests."""

from decimal import Decimal as D, localcontext
import argparse
import json
from pathlib import Path
from math import log

from . import counts, run, score

KEY = "L3-1513001"


def count_test(ps, n):
    pad = D("1e-7")

    def tails(delta):
        a = counts.count_law([min(D(1), max(D(0), p + delta)) for p in ps])
        return sum(a[: n + 1]), sum(a[n:])

    lo, hi = tails(-pad), tails(pad)
    low = min(D(1), 2 * hi[0], 2 * lo[1])
    high = min(D(1), 2 * lo[0], 2 * hi[1])
    cut = D("0.01")
    decision = "discrepancy" if high < cut else "compatible" if low >= cut else "open"
    return dict(low=float(low), high=float(high), decision=decision)


def likelihood(ps, signs, delta):
    """Monotone shifts for the entire observed pattern at fixed count."""
    shifted = [p + (delta if s else -delta) for p, s in zip(ps, signs, strict=True)]
    if any(not 0 < p < 1 for p in shifted):
        return None
    ll = sum((p if s else 1 - p).ln() for p, s in zip(shifted, signs, strict=True))
    return ll, ll - counts.count_law(shifted)[sum(signs)].ln()


def check(rows):
    pad = D("1e-7")
    assert pad == D(str(score.PAD))
    signs = [r["sign"] == 1 for r in rows]
    p, q = ([D.from_float(r[k]) for r in rows] for k in ("p", "dephase"))
    out = dict(
        n=len(rows),
        plus=sum(signs),
        expected=float(sum(p)),
        without_like_charge=sum(not row["ambiguous"] for row in rows),
        count=count_test(p, sum(signs)),
        placement=dict(decision="open", cutoff=log(200)),
    )
    bounds = []
    for delta in (-pad, D(0), pad):
        a, b = likelihood(p, signs, delta), likelihood(q, signs, -delta)
        if a is None or b is None:
            return out
        bounds.append(tuple(float(lhs - rhs) for lhs, rhs in zip(a, b, strict=True)))
    names = ("low", "nominal", "high")
    plain, conditional = zip(*bounds, strict=True)
    out["unconditional"] = dict(zip(names, plain, strict=True))
    out["placement"].update(zip(names, conditional, strict=True))
    if conditional[0] > log(200):
        out["placement"]["decision"] = "retention"
    elif conditional[2] < -log(200):
        out["placement"]["decision"] = "dephasing"
    return out


def report(root):
    data, signs = score.extract(KEY, root, 22, False)
    score.attach(data, signs)
    out = dict(
        manifest=run.booking.digest(root / "manifest.json"),
        case=KEY,
        window=22,
        padding=score.PAD,
        history=data,
        result=None,
    )
    if data["checked"]:
        rows = [r for r in data["releases"] if r["moves"] >= 2]
        with localcontext() as ctx:
            ctx.prec = 50
            out["result"] = check(rows)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    print(json.dumps(report(args.root), indent=1, allow_nan=False))
