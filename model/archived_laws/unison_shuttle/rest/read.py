"""Compare work between order-independent rests from delivered appointment slots."""

import json
from pathlib import Path
import numpy as np
from scipy.stats import norm
from .. import records
from ..current.read import layers
from ..balance import work
from ..cycles import paths, prices

HERE = Path(__file__).parent
ROOT = HERE / "sample"
PIN = "ec08e1b2ba8487c93e9ccdb7f35ffba6c23884cac568479af1152e1b52a91157"
PRICES = ("first", "mid")
METERS = ("opening", "loop", "joint", "difference")
SINGLE = float(norm.isf(0.01 / 64))


def select(info, tape):
    mesh, left, right, u, v, x = paths.arrangements(info, tape["lab"])
    for a, b in zip(left, right, strict=True):
        layers(mesh, a, b)
    loss, f, _ = work.currents(info, tape)
    np.testing.assert_array_equal(f, x - u)
    if info["initial_loads"].count(0) != info["initial_loads"].count(2) or set(
        info["final_loads"]
    ) != {1}:
        raise ValueError("expected neutral closure")
    first = ((left == 0) & (right == 0) & (f != 0)).any(axis=1)
    last = ((left == 2) & (right == 2) & (f != 0)).any(axis=1)
    cuts = (np.flatnonzero(~last[:-1] & ~first[1:]) + 1).tolist()
    moves = np.r_[0, np.cumsum(np.count_nonzero(f, axis=1))]
    pairs = info["initial_loads"].count(0) - np.r_[0, np.cumsum(loss)]
    options = [
        (i, j)
        for i in cuts
        for j in cuts
        if i < j and pairs[i] == pairs[j] > 0 and moves[i] < moves[j]
    ]
    case = dict(writes=len(f), cuts=cuts, options=len(options), selected=None)
    if not options:
        return case
    i, j = max(options, key=lambda o: moves[o[1]] - moves[o[0]])
    row = dict(i=i, j=j, moves=int(moves[j] - moves[i]), pairs=int(pairs[i]))
    for name, g, readings in work.instrument(mesh, f, *prices.instruments(tape)):
        row["gauss"] = g[i:j].sum()
        row[name] = {
            k: prices.reading(z[i:j].sum(), C[i:j, i:j].sum())
            for k, (z, C) in readings.items()
        }
    case["selected"] = row
    return case


def limits(row, k):
    return {p: row[p]["joint"]["value"] - k * row[p]["joint"]["se"] for p in PRICES}


def pooled(cases):
    kept = {k: r["selected"] for k, r in cases.items() if r["selected"] is not None}
    n = len(kept)
    if not n:
        return dict(eligible=0)
    readings = list(kept.values())
    out = dict(
        eligible=n,
        transfers=sum(r["moves"] for r in readings),
        pairs=sum(r["pairs"] for r in readings),
        gauss=np.mean([r["gauss"] for r in readings]),
    )
    for p in PRICES:
        out[p] = {}
        for m in METERS:
            rows = [r[p][m] for r in readings]
            out[p][m] = prices.reading(
                sum(r["value"] for r in rows) / n,
                sum(r["se"] ** 2 for r in rows) / n**2,
            )
    low = limits(out, 5)
    out.update(
        lower=low,
        net=min(low.values()) - out["gauss"],
        individual_threshold=SINGLE,
        individual={k: min(limits(r, SINGLE).values()) for k, r in kept.items()},
    )
    return out


def run():
    assert records.booking.digest(ROOT / "manifest.json") == PIN
    meta = json.loads((ROOT / "manifest.json").read_bytes())
    assert meta["rest_plan"] == records.booking.digest(HERE / "PLAN.md")
    cases = {key: select(info, tape) for key, info, tape in records.cases(ROOT)}
    assert len(cases) == 32
    return dict(manifest=PIN, plan=meta["rest_plan"], cases=cases, pooled=pooled(cases))


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(sum(row["writes"] for row in result["cases"].values()), result["pooled"])
