"""How many one-sided wait readings recover the groups of one release?"""

import json
from collections import Counter
from itertools import combinations

from .home_clock import LOCAL
from .phase_order import INPUTS
from .phase_price import FORECAST
from .registration import digest
from .wave_map import key


def schedules(before, done):
    if len(done) == len(before):
        yield done
        return
    ready = [e for e, need in before.items() if e not in done and need.issubset(done)]
    turn = max(done.values(), default=0) + 1
    for n in range(1, len(ready) + 1):
        for group in combinations(ready, n):
            assert len(set("".join(group))) == 2 * n
            yield from schedules(before, done | dict.fromkeys(group, turn))


def options(frame):
    before = {e: set() for e in sorted(frame["clocks"])}
    for a, b in frame["order"]:
        before[b].add(a)
    all_times = list(schedules(before, {}))
    n = Counter(max(t.values()) for t in all_times)
    forced = {e: all_times[0][e] for e in before if len({a[e] for a in all_times}) == 1}
    variable = sorted(set(before) - set(forced))
    witnesses = {}
    for e in variable:
        seen = {}
        for a in all_times:
            signature = (max(a.values()), *(a[f] for f in before if f != e))
            if signature in seen:
                witnesses[e] = [seen[signature], a]
                break
            seen[signature] = a
    assert set(variable) == set(witnesses)
    return all_times, {
        "population": dict(sorted(n.items())),
        "forced": forced,
        "variable": variable,
        "witnesses": witnesses,
    }


def waits(t):
    return {
        **{e + "-": x - 1 for e, x in t.items()},
        **{e + "+": max(t.values()) - x for e, x in t.items()},
    }


def minimum_for(one, alternatives):
    ref = waits(one)
    full = (1 << len(alternatives)) - 1
    bits = {k: 0 for k in ref}
    for i, a in enumerate(alternatives):
        for k, n in waits(a).items():
            if n != ref[k]:
                bits[k] |= 1 << i
    failures = []
    for m in range(1, len(one) + 1):
        good = []
        for subset in combinations(sorted(bits), m):
            mask = 0
            for k in subset:
                mask |= bits[k]
            if mask == full:
                good.append(subset)
        if good:
            return {"size": m, "choices": good, "failed_by_size": failures}
        failures.append(sum(1 for _ in combinations(bits, m)))
    raise ValueError("Incomplete comparisons")


def make():
    raw = json.loads(FORECAST.read_bytes())
    frame = json.loads(INPUTS[0].read_bytes())
    assert raw["inputs"]["wave_map.json"] == digest(INPUTS[0])
    labs = {}
    for t, m in frame["receivers"].items():
        all_times, proof = options(m)
        trials = raw["receivers"][t]["counts"]["times"]
        for time in trials.values():
            assert time in all_times
        proof["target"] = {
            k: minimum_for(timing, [a for a in all_times if a != timing])
            for k, timing in trials.items()
        }
        labs[t] = proof
    tr = str.maketrans(LOCAL, frame["agreement"]["match"])
    assert (
        sorted(key(*e.translate(tr)) for e in labs["A"]["variable"])
        == labs["B"]["variable"]
    )
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "source": digest(FORECAST),
        "receivers": labs,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
