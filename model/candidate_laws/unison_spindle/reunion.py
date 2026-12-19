"""What would two phase references show at a charge's return to the same home?"""
import json

import numpy as np

from . import charge_survey as cs, clock, overlap_clock as oc


def duration(rate, start, end, path):
    t = np.arange(start, end)
    return float((rate[t, path[0]]-rate[t, path]).sum())


def trial(key):
    info, tape, signs = cs.cf.delivery(key)
    diff = (tape["lo"]-tape["hi"])[:clock.STOP]
    mask, rates, chance = oc.predicted(info, diff)
    # Score each terminal detector once, including visits between departure and return.
    select = np.zeros_like(mask)
    trips = []
    for mark, start, end, path in cs.journeys(info, signs):
        if end > len(mask):
            continue
        selected = np.arange(start, end)
        home = path[0]
        visit = path[1:]+[home]
        select[selected, visit] = True
        select[selected, home] = True
        gap = {k:duration(rates[k], start, end, path)
               for k in ("fixed", "endpoint", "integrated", "unit_endpoint", "unit_integrated")}
        trips.append(dict(mark=mark, home=home, opening=start+1, closing=end, path=path, gap=gap))
    take = select[mask]
    plus = signs[:len(mask)][mask][take] > 0
    signs_used = {}
    for rate in ("endpoint", "integrated", "unit_endpoint", "unit_integrated"):
        signs_used[rate] = oc.evaluate(chance["fixed"][take], chance[rate][take], plus)
    return dict(trips=trips, signs=len(plus), scores=signs_used)


def report():
    runs = {k:trial(k) for k in cs.cf.bookings()}
    trips = [dict(key=k, **r) for k, s in runs.items() for r in s["trips"]]
    result = {}
    for label in trips[0]["gap"]:
        gap = np.array([t["gap"][label] for t in trips])
        phase = clock.LOW*clock.RHO*gap
        surprise = -2*np.log(abs(np.cos(phase/2)))
        result[label] = dict(sum=float(gap.sum()), positive=int((gap > 0).sum()),
                             largest=float(max(abs(gap))), log_surprise=float(surprise.sum()),
                             batches=int(np.ceil(np.log(20)/surprise.sum())) if surprise.sum() else None)
        if label != "fixed":
            result[label]["native_signs"] = {
                name:sum(s["scores"][label][name] for s in runs.values())
                for name in ("log_gain", "expected")}
    best = max(trips, key=lambda x:abs(x["gap"]["endpoint"]))
    return dict(count=len(trips), example=best, signs=sum(x["signs"] for x in runs.values()),
                trials=result)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
