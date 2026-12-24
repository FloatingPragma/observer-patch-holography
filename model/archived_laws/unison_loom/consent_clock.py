"""What can joint changes to the consent flag do to the moving-clock test?"""

from hashlib import sha256
import json
from math import log

import numpy as np

from . import clock_fit, consent_paths, joint_consent as jc, moving_hand as mh
from . import order_rate, return_clock
from .latency import packet
from .remote_trips import HERE, KEYS, Visits


def limits(data, cap, mirror, slack=0.):
    """Bounds for plus, before looking at which sign occurred."""
    row = data.copy()
    row["plus"] = True
    upper = mh.optimum(row, cap, mirror)
    row["plus"] = False
    lower = 1-mh.optimum(row, cap, mirror)
    slack += 1.e-6
    return np.maximum(0., lower-slack), np.minimum(1., upper+slack)


def log_factors(data, theta, *, cap=mh.TIGHT, mirror=True, slack=0.):
    forecast = clock_fit.plus(data, theta*data["age"])
    lower, upper = limits(data, cap, mirror, slack)
    target = np.clip(forecast, lower, upper)
    if (np.any(lower > upper) or not np.all((0 < target) & (target < 1))
            or not np.all((0 < forecast) & (forecast < 1))):
        raise ValueError("unresolved sign law")
    return np.where(data["plus"], np.log(forecast/target),
                    np.log((1-forecast)/(1-target)))


def bound(scores):
    """Leave any k spans uncontrolled. Report first k that escapes the test."""
    total = float(scores.sum())-1.e-7
    savings = np.cumsum(np.sort(np.maximum(scores, 0.))[::-1])
    required = int(np.count_nonzero(total-np.r_[0., savings] >= log(20)))
    return dict(log_e=total, minimum_exceptions=required)


def phase_floor(data, theta, slack=0.):
    """Test increasing upper bounds on the largest absolute principal phase."""
    for step in range(3143):
        cap = min(step/1000., np.pi)
        scores = log_factors(data, theta, cap=cap, slack=slack)
        if scores.sum()-1.e-7 < log(20):
            return dict(rejected_through=(step-1)/1000. if step else None,
                        first_retained=cap)
    raise ValueError("the full phase circle must contain the forecast")


def panel(d, theta):
    return dict(n=len(d), plus=int(d["plus"].sum()),
                positive=bound(log_factors(d, theta, mirror=False)),
                either=bound(log_factors(d, theta)),
                slack_01=bound(log_factors(d, theta, slack=.01)),
                original=mh.assess(d, theta, True, mh.TIGHT)["log_e"])


def select(key, theta, man):
    info, *_ = packet(key)
    book = Visits(key)
    dist = order_rate.delays(info, book, True)
    data, error = return_clock.read(key, theta)
    if max(error) > 1.e-6:
        raise ValueError("hand forecast disagrees with independent calculation")
    mask, _, _ = mh.intervals(data, dist, book.T, 2)
    d = data[mask]
    deadline = consent_paths.exact(book, key, info["initial_loads"])
    global_first = np.broadcast_to(deadline[:, None], (book.T+1, book.n))
    local_first = jc.spectator(book, dist)
    k = dict(joint=jc.witnesses(d, dist, book.T, global_first),
             single=jc.witnesses(d, dist, book.T, global_first, single=True),
             local=jc.witnesses(d, dist, book.T, local_first))
    if np.any((k["single"] > 0) & (k["joint"] == 0)):
        raise ValueError("single-prefix subset")
    # Separate preparation comparison. Only the opening contrast and port
    # rotations enter these probabilities. Never propagate a later link.
    first = clock_fit.observations(key, man, independent=True, stop=1)
    b = first["origin"]
    use = (dist[b, 0] > 3) & (1+dist[b, 0] <= book.T)
    if deadline[0] <= 1 or np.any(first["age"] != 1):
        raise ValueError("unprotected opening")
    return d, k, deadline, error, first[use], first


def run():
    theta = json.loads((HERE/"modular_clock.json").read_bytes())["L1"]["best"]["phase"]
    raw = (HERE/"manifest.json").read_bytes().replace(b"\r\n", b"\n")
    man = json.loads(raw)
    runs, pool, opening, all_first = {}, {}, [], []
    for key in KEYS:
        d, k, deadline, error, first, complete = select(key, theta, man)
        all_first.append(complete)
        opening.append(first)
        spans = np.column_stack((d["origin"], d["write"]-d["age"], d["write"], d["end"],
                                 k["joint"], k["single"], k["local"]))
        group = {name: d[w > 0] for name, w in k.items()}
        for name, rows in group.items():
            pool.setdefault(name, []).append(rows)
        hits = group["joint"]
        long = hits[hits["age"] >= 2]
        runs[key] = dict(deadline=deadline[:-1].tolist(),
                         opening=bound(log_factors(first, theta)), initial=len(first),
                         witnesses_sha256=sha256(spans.astype("<i4").tobytes()).hexdigest(),
                         signs=len(hits), longer=len(long), transport_error=error,
                         either=bound(log_factors(hits, theta)),
                         either_long=bound(log_factors(long, theta)))
    results = {}
    for name, parts in pool.items():
        d = np.concatenate(parts)
        results[name] = dict(all=panel(d, theta), longer=panel(d[d["age"] >= 2], theta),
                             stayed=panel(d[d["stay"]], theta))
    blank = np.concatenate(pool["joint"])
    initial = np.concatenate(opening)
    complete = np.concatenate(all_first)
    return dict(manifest_sha256=sha256(raw).hexdigest(), phase=theta, cap=mh.TIGHT, runs=runs,
                opening=panel(initial, theta),
                opening_floor=phase_floor(initial, theta),
                opening_floor_slack=phase_floor(initial, theta, .01),
                all_first=dict(n=len(complete), plus=int(complete["plus"].sum()),
                               floor=phase_floor(complete, theta)),
                opening_declared=bound(log_factors(initial, np.pi/6)),
                opening_zero=bound(log_factors(initial, theta, cap=0.)),
                comparisons=results, full_circle=bound(log_factors(blank, theta, cap=np.pi)))


if __name__ == "__main__":
    result = run()
    (HERE/"consent_clock.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(result["comparisons"]["joint"])
