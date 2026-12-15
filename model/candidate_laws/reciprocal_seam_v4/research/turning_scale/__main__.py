"""Report the comparisons and optionally every marginal count."""

import argparse
import json

import numpy as np

from ..two_lane import supply
from . import arrival, audit, battery, joint, locality, meter, predict, source, witness


def replay():
    filled, preparation, sectors = source.fill()
    data = dict(training=meter.train(filled, np.random.default_rng(1721)))
    prices = meter.prices(data["training"])
    out = dict(prices=prices, source=dict(
        work=sum(x["work"] for x in preparation),
        total_leakage=sum(x["leak"] for x in preparation),
        reversal=max(x["reverse"] for x in preparation),
        orthogonal=max(x["orthogonal"] for x in preparation)),
        rail=supply.audit(129), reference=[audit.reference(t) for t in (1, 2)])
    forecasts = predict.forecast(prices)
    rng = np.random.default_rng(1723)
    for option in ("regular", "reversed"):
        rows = arrival.flight(filled, forecasts, rng, reverse=option == "reversed")
        data[option] = rows
        out[option] = np.sum([row["misses"] for row in rows], axis=0).tolist()
    rng = np.random.default_rng(1733)
    for option in ("rotated", "omitted"):
        rows = arrival.compare(filled, rng, omit=option == "omitted")
        data[option] = rows
        out[option] = sum(row["misses"] for row in rows)
    data["sign"] = out["sign"] = arrival.commutator(filled, sectors, rng)
    rng = np.random.default_rng(1741)
    for c in meter.CASES:
        out[c] = dict(controller=[audit.controller(filled, c, d) for d in (0, 1)])
        if c != "pair":
            records, route = audit.checks(filled, c, rng)
            data[c] = dict(records=records, route=route)
            out[c].update(charge=audit.charge(records, prices[c]["scale"]["unit"]), route=route)
    rng = np.random.default_rng(1747)
    for name in ("witness", "scalar", "distributed"):
        data[name] = witness.records(rng, scalar=name == "scalar", spread=name == "distributed")
        out[name] = witness.bound(data[name])
    rng = np.random.default_rng(1753)
    for name in ("local", "spread"):
        data[name] = locality.hold(rng, spread=name == "spread")
        turn = out["distributed" if name == "spread" else "witness"]
        out[name] = dict(origin=data[name], anticommutator=locality.limit(turn, data[name]))
    data["joint"] = joint.sample(filled, np.random.default_rng(1759))
    data["battery"], out["battery"] = battery.exposure(filled)
    data["angular"] = out["angular"] = battery.angular(filled)
    out["joint"] = [dict(field=r["field"], shared=r["shared"], unit=joint.mixed(r["rates"]))
                    for r in data["joint"]]
    return out, data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    summary, raw = replay()
    print(json.dumps(dict(summary=summary, records=raw) if args.raw else summary, indent=2))
