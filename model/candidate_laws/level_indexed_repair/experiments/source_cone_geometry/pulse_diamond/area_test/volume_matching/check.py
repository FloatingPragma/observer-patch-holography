"""Compare all equal-date nested pulse cuts under one positive additive ruler."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
AREA = HERE.parent
sys.path.insert(0, str(AREA))
from check import closure  # noqa: E402
from read import CUT, MASKS, MATERIAL, after_source, book, incidence, interval, load  # noqa: E402


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


def arm(parts, stored):
    records, _, index, paid, got, _, dag = parts
    keys = tuple(tuple(t) for t in stored["identifiedTickets"])
    a, b = (tuple(stored[n]) for n in ("startTicket", "endTicket"))
    assert set(index[t] for t in keys) == interval(index[a], index[b], dag)
    dates = [(records[paid[t]][:3], records[got[t]][:3]) for t in keys]
    before, after = closure([index[t] for t in keys], dag)
    for x in ((432, 2, 692), (34, 1, 645)):
        if x in keys:
            i = keys.index(x)
            assert {index[keys[j]] for j in indices(before[i])} == interval(
                index[a], index[x], dag
            )
            assert {index[keys[j]] for j in indices(after[i])} == interval(
                index[x], index[b], dag
            )
    return keys, dates, before, after, (keys.index(a), keys.index(b))


def nested(left, right):
    keys, dates, pre, post, ends = left
    keys2, dates2, pre2, post2, ends2 = right
    assert keys == keys2 and ends == ends2
    eligible = [i for i in range(len(keys)) if i not in ends and dates[i] == dates2[i]]
    rows = []
    for i in eligible:
        for name, p, q in (("past", pre[i], pre2[i]), ("future", post[i], post2[i])):
            # Both endpoints count. Their own contribution cancels identically.
            rows.append((i, name, p, q, q & ~p, p & ~q))
    one = [row for row in rows if bool(row[4]) != bool(row[5])]
    assert len(one) == sum(bool(plus or minus) for *_, plus, minus in rows)
    forces = 0
    for *_, plus, minus in one:
        forces |= plus | minus
    worst = max(one, key=lambda r: (r[4] | r[5]).bit_count()) if one else None
    discrepancy = max(abs(p.bit_count() - q.bit_count()) for _, _, p, q, _, _ in rows)

    def certificate(row):
        i, name, p, q, plus, minus = row
        return {
            "anchor": keys[i],
            "dates": dates[i],
            "nested": name,
            "counts": [p.bit_count(), q.bit_count()],
            "gained": [keys[j] for j in indices(plus)],
            "lost": [keys[j] for j in indices(minus)],
        }

    universal = all(
        (p & ~forces).bit_count() == (q & ~forces).bit_count()
        for _, _, p, q, _, _ in rows
    )
    return dict(
        members=len(keys),
        equalDateInteriorAnchors=len(eligible),
        distinctMemberships=sum(bool(p or m) for *_, p, m in rows),
        strictInclusions=len(one),
        forcedZeroCount=forces.bit_count(),
        forcedZero=[keys[j] for j in indices(forces)],
        uniformSurvivorsMatch=universal,
        largestUniformDifference=discrepancy,
        largestStrictInclusion=certificate(worst) if worst else None,
    )


def hasse(pre, post, ends):
    n = len(pre)
    topo = sorted(range(n), key=lambda v: pre[v].bit_count())
    incoming = [[] for _ in range(n)]
    outgoing = [[] for _ in range(n)]
    for v in topo:
        candidates = pre[v] ^ (1 << v)
        for u in reversed(topo):
            if candidates & (1 << u):
                incoming[v].append(u)
                outgoing[u].append(v)
                candidates &= ~pre[u]
            if not candidates:
                break
    a, b = ends
    f = [0] * n
    g = [0] * n
    f[a] = g[b] = 1
    for v in topo:
        for u in outgoing[v]:
            f[u] += f[v]
    for v in reversed(topo):
        for u in incoming[v]:
            g[u] += g[v]
    for v in topo:
        downward = upward = 1 << v
        for u in incoming[v]:
            assert all(u == k or not pre[u] & (1 << k) for k in incoming[v])
            downward |= pre[u]
        for u in outgoing[v]:
            upward |= post[u]
        assert downward == pre[v] and upward == post[v]
    assert f[b] == g[a] and f[b] > 0
    return [x * y for x, y in zip(f, g)], f[b], outgoing


def spatial(left, right):
    keys, dates, lpre, lpost, ends = left
    _, dates2, rpre, rpost, _ = right
    n = len(keys)
    weights, lt, lout = hasse(lpre, lpost, ends)
    rw, rt, rout = hasse(rpre, rpost, ends)
    allowed = ((1 << n) - 1) ^ sum(1 << v for v in ends)
    inc = [allowed & ~(lpre[v] | lpost[v] | rpre[v] | rpost[v]) for v in range(n)]
    # For this pair each native order has width three, certified previously
    # by an explicit chain cover. Verify the upper bound here via the chain
    # counts below: no four vertices can be incomparable in the left order.
    for i in indices(allowed):
        ux = allowed & ~(lpre[i] | lpost[i]) & ~((1 << (i + 1)) - 1)
        for j in indices(ux):
            jv = ux & ~(lpre[j] | lpost[j]) & ~((1 << (j + 1)) - 1)
            for k in indices(jv):
                assert not jv & ~(lpre[k] | lpost[k]) & ~((1 << (k + 1)) - 1)
    by_weight = defaultdict(int)
    for i in indices(allowed):
        by_weight[weights[i], rw[i]] |= 1 << i
    count = [0] * 4
    matched = [0] * 4
    best = {}
    swap = sum(1 << keys.index(key) for key in ((371, 2, 688), (434, 2, 690)))

    def save(cut):
        count[len(cut)] += 1
        bits = sum(1 << v for v in cut)
        pl, pr, fl, fr = 0, 0, 0, 0
        for v in cut:
            pl |= lpre[v]
            pr |= rpre[v]
            fl |= lpost[v]
            fr |= rpost[v]
        if pl != pr:
            return
        assert fl == fr and pl & fl == bits and (pl | fl).bit_count() == n
        p, f = pl ^ bits, fl ^ bits
        matched[len(cut)] += 1
        score = (len(cut), min(p.bit_count(), f.bit_count()), tuple(-v for v in cut))
        categories = ["balanced"]
        if swap & p == swap:
            categories.append("containsBothSwappedTicketsInPast")
        for name in categories:
            if name not in best or score > best[name][0]:
                best[name] = (score, cut, p, f)

    for i in indices(allowed):
        if (weights[i], rw[i]) == (lt, rt):
            save((i,))
        for j in indices(inc[i] & ~((1 << (i + 1)) - 1)):
            missing = (lt - weights[i] - weights[j], rt - rw[i] - rw[j])
            if missing == (0, 0):
                save((i, j))
            for k in indices(
                inc[i] & inc[j] & ~((1 << (j + 1)) - 1) & by_weight.get(missing, 0)
            ):
                save((i, j, k))
    witnesses = {}
    for name, (_, cut, p, f) in best.items():
        for edges in (lout, rout):
            path = {ends[0]}
            stack = [ends[0]]
            while stack:
                for u in edges[stack.pop()]:
                    if u not in cut and u not in path:
                        path.add(u)
                        stack.append(u)
            assert ends[1] not in path and set(indices(p)) == path
        witnesses[name] = {
            "cut": [keys[i] for i in cut],
            "cutDates": [dates[i] for i in cut],
            "strictPastAndFuture": [p.bit_count(), f.bit_count()],
            "strictPastRelations": [
                sum((r[v] & p).bit_count() - 1 for v in indices(p))
                for r in (lpre, rpre)
            ],
            "pathContributions": [[w[v] for v in cut] for w in (weights, rw)],
        }
        assert all(dates[i] == dates2[i] for i in cut)
    return {
        "strictInteriorCutsBySize": count[1:],
        "withIdenticalPastAndFutureBySize": matched[1:],
        "totalSaturatedPaths": [lt, rt],
        "witnesses": witnesses,
    }


def run():
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): r for h, r in native["sites"].items()}
    science = load(MATERIAL / "paired-1501.json.gz")
    frozen = load(AREA.parent / "intervals.json.gz")["arms"]
    arms = {}
    for m in MASKS:
        st = after_source(
            sites, book(native["modes"]["location"]["runs"][str(m)]["words"])
        )
        parts = incidence(st, book(science[str(m)]["11+10"]))
        arms[m] = arm(parts, frozen[f"1501/{m}"]["intervals"]["8"])
    results = {f"{m}-{m + 1}": nested(arms[m], arms[m + 1]) for m in MASKS if not m % 2}
    all_forced = set.union(*(set(r["forcedZero"]) for r in results.values()))
    for m in MASKS:
        if m % 2:
            continue
        keys, dates, pre, post, ends = arms[m]
        _, dates2, pre2, post2, _ = arms[m + 1]
        keep = sum(1 << i for i, t in enumerate(keys) if t not in all_forced)
        for i in range(len(keys)):
            if i not in ends and dates[i] == dates2[i]:
                assert not (pre[i] ^ pre2[i]) & keep and not (post[i] ^ post2[i]) & keep
    assert len(all_forced) == 100
    results["10-11"]["commonSpatialCuts"] = spatial(arms[10], arms[11])
    results["commonAcrossPairs"] = {
        "forcedZeroCount": len(all_forced),
        "unionOfParentMembers": len(set.union(*(set(v[0]) for v in arms.values()))),
    }
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    raw = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    dest = HERE / "records.json"
    if args.record:
        dest.write_text(raw)
    else:
        assert raw == dest.read_text()
