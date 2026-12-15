"""Emit an observer report or include the full independent count tables with --raw."""

import argparse
import json

import numpy as np

from . import apparatus, exchange, guide, identity, motion, prepare, returns, supply, switch, training


def replay():
    filled, source = prepare.Fill(guide.graph()).run()
    records = dict(scale=training.sample(filled, np.random.default_rng(1669)))
    prices = training.read(records["scale"])
    forecasts = training.predict(prices)
    out = dict(preparation=source, rails=[supply.audit(n) for n in (1, 2, 4, 8, 16, 32, 33)],
               readings=prices, switches={c: switch.audit(filled, c) for c in apparatus.CASES})
    rng = np.random.default_rng(1693)
    for name in ("charged", "unwound"):
        rows = returns.check(filled, forecasts, rng, unwind=name == "unwound")
        records[name] = rows
        out[name] = dict(tested=2*len(rows), misses=sum(x["misses"] for x in rows))
    sites = np.random.default_rng(1697)
    probes = np.random.default_rng(1699)
    for case in apparatus.CASES[:2]:
        history = motion.sample(filled, case, sites)
        charge = identity.sample(filled, case, probes)
        records[case] = dict(history=history, charge=charge)
        scale = prices[case]["scale"]
        arrival = motion.check(history, scale["gain"])
        excess = motion.arrival(history[5], 21, scale["gain"])
        test = identity.read(charge, scale["unit"])
        misses = identity.check_positions(test, excess, arrival[-1]["allowance"], scale["unit"])
        out[case] = dict(arrival=arrival, charge=test, field_misses=misses)
    for case in apparatus.CASES[:2]:
        signs = exchange.sample(filled, case, probes)
        records[case]["exchange"] = signs
        out[case]["exchange"] = signs
    return out, records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    summary, raw = replay()
    print(json.dumps(dict(summary=summary, records=raw) if args.raw else summary, indent=2))
