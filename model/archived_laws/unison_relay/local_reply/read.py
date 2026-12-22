"""Single-word decisions, followed by path and intervention audits on both panels."""

from collections import Counter
import json
from itertools import product

import numpy as np
from scipy.stats import binomtest, binom

from ...unison_reply import front, packet
from . import runs, return_runs as fresh, journal, repeat


def interval(x, n):
    ci = binomtest(x, n).proportion_ci(confidence_level=0.95, method="exact")
    return [ci.low, ci.high]


def decision(words, write, home):
    # No future word, later import, trial label or other history.
    if len(words) < write:
        return 0
    return journal.vacant(words[write - 1, home, -1])


def audit_inputs(arm, n, p, bias, reply, suffix=None):
    """Recover every opening difference, including the untouched peer draws."""
    i, t, h = arm
    rng = np.random.default_rng([runs.SEED, n, 1])
    ballot = rng.permutation(20)
    if p == "fixed":
        ballot = runs.prior.Inputs(0, 0).permutation(20)
    np.testing.assert_array_equal(i["ballots"], ballot)
    expected = np.ones(20)
    expected[1], expected[9] = 0, 2
    np.testing.assert_array_equal(i["initial_loads"], expected)
    pairs = front.field.layout(i).pair.tolist()
    result = []
    failures = 0
    for k in range(1, len(h) + 1):
        if k == 3 and suffix is not None:
            rng = np.random.default_rng([fresh.SEED, *suffix, 1])
        lo, hi = rng.normal(size=(2, 30))
        rng.normal(size=(12, 4))
        rng.normal(size=30)
        if k <= 3:
            for j, (a, b) in enumerate(pairs):
                for who, x, y, other in ((a, lo, hi, b), (b, hi, lo, a)):
                    if who not in (1, 12):
                        continue
                    plus = (who == 1 and other == 0 and k == 2 and bias) or (
                        who == 12 and other == 11 and k == 3 and reply
                    )
                    x[j] = 12 if plus else -12
                    failures += int((x[j] > y[j]) != bool(plus))
        result.append((lo - hi) * np.sqrt(6))
    np.testing.assert_allclose(t["lo"] - t["hi"], result, rtol=0, atol=1e-10)
    return failures


def initial():
    data = {}
    failures = writes = 0
    for (key, p, n, a, b), (name, arm) in zip(runs.cases(), runs.load(), strict=True):
        if name != key:
            raise ValueError("key")
        i, t, h = arm
        w = front._words(i)
        r = decision(w, 2, 12)
        y = decision(w, 3, 1)
        failures += audit_inputs(arm, n, p, a, b and r)
        writes += len(h)
        data[p, n, a, b] = (r, y, min(3, len(h)))
    totals = {}
    for p in ("fixed", "random"):
        rows = {}
        for a, b in product((0, 1), repeat=2):
            outcomes = [data[p, n, a, b] for n in range(runs.N)]
            rows[f"{a}-{b}"] = dict(
                stops_before_2=sum(k < 2 for r, y, k in outcomes),
                stops_before_3=sum(k < 3 for r, y, k in outcomes),
                requests=sum(r for r, y, k in outcomes),
                vacant_at_1=sum(y for r, y, k in outcomes),
                vacant_without_receipt=sum(y and not r for r, y, k in outcomes),
                missed_after_receipt=sum(r and not y for r, y, k in outcomes),
            )
        summary = {}
        for label, idx, off, on in (
            ("request", 0, (0, 0), (1, 0)),
            ("answer", 1, (1, 0), (1, 1)),
        ):
            d = [
                data[(p, n) + on][idx] - data[(p, n) + off][idx] for n in range(runs.N)
            ]
            summary[label] = dict(
                plus=d.count(1),
                minus=d.count(-1),
                gap=sum(d) / runs.N,
                positive_interval=interval(d.count(1), runs.N),
                balanced_accuracy=(1 + sum(d) / runs.N) / 2,
            )
        totals[p] = dict(arms=rows, paired=summary)
    starts = [(p, n) for p in totals for n in range(runs.N) if data[p, n, 1, 0][0]]
    if tuple(starts) != fresh.STARTS:
        raise ValueError("not all received requests")
    return dict(
        receipt=packet.digest(runs.BOOK),
        runs=len(data),
        writes=writes,
        failures=failures,
        panels=totals,
    )


def predicate(t):
    # Non-endpoint contacts only. The order comes from the first two writes.
    high = t["lo"][2] > t["hi"][2]
    forward = (not high[14]) and high[19] and (not high[21]) and (not high[8])
    cancel = all(high[x] for x in (27, 3, 2, 6))
    return int(forward), int(cancel)


def trace_vacancy(i, t, write):
    path = []
    words = front._words(i)[write - 1]
    for a, b in front._contacts(t["lab"][write - 1]):
        slot = t["lab"][write - 1, a].tolist().index(b)
        code = words[a, slot]
        old, peer, new, other = code // 27, code // 9 % 3, code // 3 % 3, code % 3
        if old == 0 and other == 0:
            start, end = int(a), int(b)
        elif peer == 0 and new == 0:
            start, end = int(b), int(a)
        else:
            continue
        if not path:
            path = [start]
        if start != path[-1]:
            raise ValueError("discontinuous vacancy")
        path.append(end)
    return path


def match(arm, original):
    i, t, h = arm
    j, u, g = original
    for key in ("initial_loads", "faces", "neighbors", "partners", "ballots"):
        if i[key] != j[key]:
            raise ValueError("preparation")
    np.testing.assert_array_equal(front._words(i)[:2], front._words(j)[:2])
    np.testing.assert_array_equal(h[:2], g[:2])
    for k in t:
        np.testing.assert_array_equal(t[k][:2], u[k][:2])
    np.testing.assert_array_equal(t["lab"][2], u["lab"][2])


def followup(panel=fresh):
    rows = json.loads(panel.BOOK.read_bytes())["cases"]
    results = {}
    failures = writes = 0
    with np.load(runs.DATA, allow_pickle=False) as archive:
        origins = {
            (p, n, b): packet.unpack(archive, f"{p}-{n}-1-{b}")
            for p, n in fresh.STARTS
            for b in (0, 1)
        }
    off = None
    for (name, p, n, r, b), (key, arm) in zip(panel.cases(), panel.load(), strict=True):
        if key != name:
            raise ValueError("order")
        i, t, h = arm
        w = front._words(i)
        writes += len(h)
        y = decision(w, 3, 1)
        mid = journal.vacant(w[2, 1, 1])
        audit = journal.observe(arm, rows[key], b)
        if not audit["request"] or audit["answer"] != y or audit["fire"] != bool(b):
            raise ValueError("live switch")
        match(arm, origins[p, n, b])
        failures += audit_inputs(arm, n, p, 1, b, (fresh.STARTS.index((p, n)), r))
        if not b:
            off = arm, audit
            if y or mid:
                raise ValueError("false answer")
            continue
        journal.pair(off, (arm, audit), (11, 12), True)
        at1 = runs.prior.belt.base.INCIDENT[1]
        for ch in ("lo", "hi"):
            np.testing.assert_array_equal(t[ch][2, at1], off[0][1][ch][2, at1])
        off = None
        eligible = (p, n) == ("fixed", 38)
        forward, cancel = predicate(t)
        if (mid, y) != (
            int(eligible) * forward,
            int(eligible) * forward * (1 - cancel),
        ):
            raise ValueError("changed path prediction")
        rec = results.setdefault(
            f"{p}-{n}",
            dict(
                pairs=0,
                forward=0,
                cancel=0,
                blocked=0,
                mid=0,
                arrivals=[],
                paths=Counter(),
                sample=None,
            ),
        )
        rec["pairs"] += 1
        rec["mid"] += mid
        if eligible:
            rec["forward"] += forward
            rec["cancel"] += cancel
            rec["blocked"] += forward * cancel
        path = trace_vacancy(i, t, 3)
        rec["paths"]["-".join(map(str, path))] += 1
        if y:
            if path != list(runs.prior.BACK) or trace_vacancy(i, t, 2) != list(
                runs.prior.OUT
            ):
                raise ValueError("unexpected return")
            rec["arrivals"].append(r)
            if rec["sample"] is None:
                rec["sample"] = dict(
                    key=key,
                    request=w[1, 12].tolist(),
                    answer=w[2, 1].tolist(),
                    route=path,
                    stop=len(h),
                    active=rows[key]["seals"][1]["active_sha256"],
                )
    for k, s in results.items():
        count = len(s["arrivals"])
        n = s["pairs"]
        s["positive_interval"] = interval(count, n)
        s["mean"] = n * 15 / 256 if k == "fixed-38" else 0
        if k == "fixed-38":
            s["binomial_upper"] = float(binom.sf(count - 1, n, 15 / 256))
            s["binomial_two_sided"] = binomtest(count, n, 15 / 256).pvalue
    return dict(
        receipt=packet.digest(panel.BOOK),
        runs=len(rows),
        writes=writes,
        failures=failures,
        starts=results,
    )


def report():
    return dict(initial=initial(), followup=followup(), repeat=followup(repeat))


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
