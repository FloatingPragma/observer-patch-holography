"""Calculate finite histories, clock inferences and charged transfer predictions."""

import argparse
from collections import Counter
from dataclasses import asdict
import json

from ......reciprocal_seam_v5.spheres import PINS
from ..law import Repair
from ..order import WEAK
from .bank import audit
from .experiment import addresses, appointments, extent, face
from .individual.experiment import report as individual_costs
from .movement.experiment import compare as movement
from .movement.ring.experiment import report as ring_report
from .neutral import comparison as occupation_comparison
from .phase import POWER, RADIUS, SHORT_RADIUS, counts
from .process import certificate, check, settle, start
from .reader import read
from .routes import compare as route_comparison
from .source import example
from .transfer import predict
from .words import carrier


def history(net, seeds, rule, reverse, verbose):
    log = settle(net, start(net, seeds), rule, reverse)
    receipt = check(net, log, rule)
    receipt.update(seeds=seeds, descending=reverse,
                   counters=Counter(r.counter for r in log.final))
    if verbose:
        receipt["history"] = log
    return log.final, receipt


def comparison(net, rule, verbose):
    homes = addresses(net)
    x, a, _ = homes
    proof = certificate(net, rule)
    final, forward = history(net, [(0, 1, 0)], rule, False, verbose)
    other, backward = history(net, [(0, 1, 0)], rule, True, verbose)
    if final != other or {r.counter for r in final} != {proof["magnitude"]}:
        raise ArithmeticError("The booking orders disagree")
    weights = {u: extent(net, u) for u in homes}
    ticks, data, trains = appointments(net, final, rule, homes)
    small, full, _ = appointments(net, final, rule, homes, unfiltered=True)
    locked = read(data, homes, weights)
    direct = read(full, homes, weights)
    records = 2*len(trains)*(POWER+1)
    result = {"rule": rule, "induction": proof, "bookings": [forward, backward],
              "faces": {u: face(net, u) for u in homes},
              "movement": movement(net, final, rule),
              "individual": individual_costs(net, final, rule, verbose=verbose),
              "diagonal": {"tick_settings": ticks, "contrast_radius": RADIUS,
                           "coherent": example(net, final, rule, verbose=verbose),
                           "occupations": occupation_comparison(net, final, rule, exhaustive=verbose),
                           "routes": route_comparison(net, final, rule),
                           "neighbours": audit(net, final, rule),
                           "means": records, "shots_per_mean": counts(records),
                           "inferred": locked},
              "unfiltered": {"short_tick_settings": small, "contrast_radius": SHORT_RADIUS,
                             "neighbours": audit(net, final, rule, unfiltered=True),
                             "inferred_envelope": direct}}
    if verbose:
        result["diagonal"]["trains"] = [{"setting": s, "mean": t} for s, t in trains.items()]
    if locked["exchange_in_steps"] is not None:
        result["ring"] = ring_report(net, final, rule, verbose=verbose)
        result["transfer"] = predict(net, final, rule, locked, x, a, ticks[a])
        result["unfiltered"]["transfer"] = predict(
            net, final, rule, direct, x, a, small[a], checks=1)
    return result


def sphere(level, verbose=False):
    net = carrier(level)
    rules = (Repair(), WEAK, Repair(branch="global"), Repair(0.))
    out = {"level": level, "sha256": PINS["levels"][str(level)]["archive"],
           "homes": addresses(net), "comparisons": [comparison(net, r, verbose) for r in rules]}
    if level == 1:
        opposed = [(0, 1, 0), (16, -1, 0)]
        out["controls"] = [history(net, seeds, Repair(), reverse, verbose)[1]
                           for seeds, reverse in (([], False), (opposed, False), (opposed, True))]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=range(1, 5))
    parser.add_argument("--records", action="store_true", help="Include local histories and trains")
    args = parser.parse_args()
    levels = (args.level,) if args.level else range(1, 5)
    result = {"source": "Paired Seam, local settling. Calculated on deposited wiring.",
              "release": PINS["release"], "seed": PINS["seed"],
              "spheres": [sphere(i, args.records) for i in levels]}
    print(json.dumps(result, default=asdict, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
