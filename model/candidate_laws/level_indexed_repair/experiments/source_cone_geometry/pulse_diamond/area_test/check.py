"""Check a four-volume calibration on the registered matched-ticket diamonds."""

import argparse
from collections import Counter, deque
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import CUT, MASKS, MATERIAL, after_source, book, incidence, interval, load  # noqa: E402

SCALE = 10**6


def bounds(a, b, n):
    """Exact rational enclosure of (fourth_root(a) + fourth_root(b))**4 / n."""
    roots = [isqrt(isqrt(v * SCALE**4)) for v in (a, b)]
    lower = sum(roots)
    upper = lower + sum(r**4 != v * SCALE**4 for r, v in zip(roots, (a, b)))
    return tuple(Fraction(r**4, SCALE**4 * n) for r in (lower, upper))


def closure(members, dag):
    where = {n: i for i, n in enumerate(members)}
    edges = [[where[v] for v in dag[0][u] if v in where] for u in members]
    before = [1 << i for i in range(len(edges))]
    after = before.copy()
    pending = [0] * len(edges)
    for targets in edges:
        for v in targets:
            pending[v] += 1
    ready = deque(i for i, count in enumerate(pending) if count == 0)
    order = []
    while ready:
        u = ready.popleft()
        order.append(u)
        for v in edges[u]:
            before[v] |= before[u]
            pending[v] -= 1
            if not pending[v]:
                ready.append(v)
    assert len(order) == len(members)
    for u in reversed(order):
        for v in edges[u]:
            after[u] |= after[v]
    return before, after


def tests(keys, before, after):
    n = len(keys) - 2
    rows = []
    for key, pred, succ in zip(keys, before, after):
        a, b = pred.bit_count() - 2, succ.bit_count() - 2
        if min(a, b) >= 32:
            lo, hi = bounds(a, b, n)
            rows.append((lo, hi, key, a, b))
    output = {}
    for limit in (32, 64, 128):
        kept = [r for r in rows if min(r[3:]) >= limit]
        result = {"candidates": len(kept)}
        if kept:
            lo, _, key, a, b = max(kept)
            hi = max(r[1] for r in kept)
            result.update(
                witness=key, childCounts=[a, b], maxLower=str(lo), maxUpper=str(hi)
            )
        output[str(limit)] = result
    return {"parentCount": n, "splitTests": output}


def width(keys, after):
    """Certify width by an incomparable set and an equally small chain cover."""
    n = len(keys)
    edges = [bits ^ (1 << i) for i, bits in enumerate(after)]
    left, right = [-1] * n, [-1] * n
    for start in range(n):
        seen, parents = 0, {}
        queue = deque([start])
        while queue:
            u = queue.popleft()
            targets = edges[u] & ~seen
            seen |= targets
            finish = -1
            while targets:
                bit = targets & -targets
                targets ^= bit
                v = bit.bit_length() - 1
                parents[v] = u
                if right[v] == -1:
                    finish = v
                    break
                queue.append(right[v])
            if finish != -1:
                while finish != -1:
                    u = parents[finish]
                    old = left[u]
                    right[finish], left[u] = u, finish
                    finish = old
                break
    # Alternating reachability gives a candidate maximum incomparable set.
    queue = deque(i for i, v in enumerate(left) if v == -1)
    seen_left, seen_right = set(queue), 0
    while queue:
        u = queue.popleft()
        targets = edges[u] & ~seen_right
        seen_right |= targets
        while targets:
            bit = targets & -targets
            targets ^= bit
            mate = right[bit.bit_length() - 1]
            assert mate != -1
            if mate not in seen_left:
                seen_left.add(mate)
                queue.append(mate)
    anti = sorted(i for i in seen_left if not (1 << i) & seen_right)
    mask = sum(1 << i for i in anti)
    assert all(not edges[i] & mask for i in anti)
    # Verify the independent upper bound by walking each recorded chain.
    starts = [i for i in range(n) if right[i] == -1]
    covered = set()
    for i in starts:
        while i != -1:
            assert i not in covered
            covered.add(i)
            j = left[i]
            assert j == -1 or (edges[i] & (1 << j) and right[j] == i)
            i = j
    assert len(covered) == n and len(starts) == len(anti)
    return {"width": len(anti), "antichain": [keys[i] for i in anti]}


def run():
    assert bounds(16, 16, 256) == (1, 1)  # Equal collinear durations.
    assert bounds(16, 16, 625)[1] < 1  # Longer straight separation.
    frozen = load(HERE.parent / "intervals.json.gz")["arms"]
    output, matched = {}, []
    equal_controls = {}
    source = {}
    for seed in (1500, 1501):
        parent = CUT if seed == 1500 else CUT / "nested_sources"
        raw = load(parent / f"books-202-{seed}.json.gz")
        sites = {int(h): s for h, s in raw["sites"].items()}
        probes = load(MATERIAL / f"paired-{seed}.json.gz")
        for m in MASKS:
            initial = raw["modes"]["location"]["runs"][str(m)]["words"]
            words = book(initial)
            st = after_source(sites, words)
            if seed == 1501:
                nets = [
                    [
                        sum(1 if w & 7 < 3 else -1 for w in words.get(h, b""))
                        for h in pair
                    ]
                    for pair in raw["sourcePairs"]
                ]
                assert all(sorted(net) == [0, 1] for net in nets)
                assert sum(bit[1] << i for i, bit in enumerate(nets)) == m
                source[m] = nets
            parts = incidence(st, book(probes[str(m)]["11+10"]))
            records, _, index, sent, received, _, dag = parts
            assert dag[2]
            for rank in (7, 8):
                row = frozen[f"{seed}/{m}"]["intervals"][str(rank)]
                keys = [tuple(k) for k in row["identifiedTickets"]]
                assert sorted(keys) == keys and all(k in received for k in keys)
                members = [index[k] for k in keys]
                assert set(members) == interval(
                    index[tuple(row["startTicket"])],
                    index[tuple(row["endTicket"])],
                    dag,
                )
                before, after = closure(members, dag)
                result = tests(keys, before, after)
                for split in result["splitTests"].values():
                    if split["candidates"]:
                        x = index[tuple(split["witness"])]
                        a = index[tuple(row["startTicket"])]
                        b = index[tuple(row["endTicket"])]
                        assert split["childCounts"] == [
                            len(interval(a, x, dag)) - 2,
                            len(interval(x, b, dag)) - 2,
                        ]
                output[f"{seed}/{m}/{rank}"] = result
                if seed == 1501:
                    dates = [
                        tuple((records[side[k]][0:3]) for side in (sent, received))
                        for k in keys
                    ]
                    equal_controls[m, rank] = keys, after, dates
    for m in sorted(MASKS):
        if m & 1:
            continue
        for rank in (7, 8):
            keys, order, dates = equal_controls[m, rank]
            keys2, order2, dates2 = equal_controls[m + 1, rank]
            if keys != keys2:
                continue
            diff = [a ^ b for a, b in zip(order, order2)]
            result = dict(
                masks=[m, m + 1],
                rank=rank,
                members=len(keys),
                orderDifferences=sum(d.bit_count() for d in diff),
                datesDiffer=sum(a != b for a, b in zip(dates, dates2)),
                strictRelations=[
                    sum(row.bit_count() - 1 for row in o) for o in (order, order2)
                ],
                transverse=[width(keys, o) for o in (order, order2)],
            )
            if any(diff):
                i = next(i for i, d in enumerate(diff) if d)
                j = (diff[i] & -diff[i]).bit_length() - 1
                result.update(
                    orderWitness=[keys[i], keys[j]],
                    precedes=[bool(o[i] & (1 << j)) for o in (order, order2)],
                )
            matched.append(result)
    # The same-source variation used in the original pulse assay. Check equality
    # of the two entire distributions, including absolute ticket identities.
    dist = {1: Counter(), -1: Counter()}
    means = {1: [], -1: []}
    widths = {1: Counter(), -1: Counter()}
    event = {1: [], -1: []}
    for pair in matched:
        assert pair["rank"] == 8
        for j, m in enumerate(pair["masks"]):
            sign = (-1) ** (m & 13).bit_count()
            keys = tuple(equal_controls[m, 8][0])
            dist[sign][keys] += 1
            widths[sign][pair["transverse"][j]["width"]] += 1
            means[sign].append(pair["strictRelations"][j])
            event[sign].append(source[m] == [[0, 1], [0, 1], [1, 0], [0, 1]])
    assert dist[1] == dist[-1] and sum(dist[1].values()) == 4
    assert widths[1] == widths[-1] and sum(event[1]) == 1 and not any(event[-1])
    mean = Fraction(sum(means[1]) + sum(means[-1]), 8)
    slope = Fraction(sum(means[1]) - sum(means[-1]), 8)
    assert (mean, slope) == (Fraction(727427, 8), Fraction(-181, 8))
    relations = {
        m: p["strictRelations"][j] for p in matched for j, m in enumerate(p["masks"])
    }
    controls = []
    for swaps in [[(6, 7)], [(14, 15)], [(6, 7), (15, 14)]]:
        delta = Counter()
        for u, v in swaps:
            assert equal_controls[u, 8][0] == equal_controls[v, 8][0]
            delta[u] -= 1
            delta[v] += 1
        assert delta[11] == 0 and sum(delta.values()) == 0
        marginal = [
            sum(dw * source[m][i][1] for m, dw in delta.items()) for i in range(4)
        ]
        affected_pairs = [
            [i, j]
            for i in range(4)
            for j in range(i + 1, 4)
            if any(
                sum(
                    dw
                    for m, dw in delta.items()
                    if (source[m][i][1], source[m][j][1]) == (x, y)
                )
                for x in (0, 1)
                for y in (0, 1)
            )
        ]
        controls.append(
            dict(
                swaps=swaps,
                strictRelationSlope=sum(dw * relations[m] for m, dw in delta.items()),
                singleSwitchSlopes=marginal,
                changedPairsZeroIndexed=affected_pairs,
            )
        )
    assert [c["strictRelationSlope"] for c in controls] == [17, -51, 68]
    assert controls[-1]["singleSwitchSlopes"] == [0] * 4 and controls[-1][
        "changedPairsZeroIndexed"
    ] == [[0, 3]]
    return {
        "intervals": output,
        "heldEqualMembershipPairs": matched,
        "heldParity": {
            "sourcePairs": raw["sourcePairs"],
            "fundingFromSourceBooks": source,
            "strictRelationsMeanAtZero": str(mean),
            "strictRelationsSlope": str(slope),
            "sourceEventCountsByEvenOddParity": [sum(event[side]) for side in (1, -1)],
            "fixedBinaryEntropyControls": controls,
        },
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    target = HERE / "results.json"
    if args.record:
        target.write_text(data)
    else:
        assert target.read_text() == data
