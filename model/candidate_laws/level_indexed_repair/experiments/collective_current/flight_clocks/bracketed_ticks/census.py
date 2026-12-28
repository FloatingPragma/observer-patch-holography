"""Enumerate dark-matched clock ticks in causal intervals between marked returns."""

import argparse
from collections import Counter, defaultdict
from itertools import pairwise
import json
from pathlib import Path
from itertools import combinations_with_replacement
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from returns import groups
from read import book_order
from geometry import decode, reachable


def common_prefix(a, b):
    for j, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return j
    return min(len(a), len(b))


def train(setting, events, prefix_ticks, stamp, before, after, named, excluded):
    past = [reachable(before, e) for e in events]
    future = [reachable(after, e) for e in events]
    by_clock = defaultdict(set)
    for tick in prefix_ticks:
        if stamp[tick][0] not in excluded:
            by_clock[stamp[tick][0]].add(tick)
    selected = []
    for clock, ticks in by_clock.items():
        # Two chains (three targets and one clock). Every linear extension of
        # the induced suborder extends to the full finite partial order.
        limits = [
            (len(ticks & previous), len(ticks - following))
            for previous, following in zip(past, future)
        ]
        pairs = {
            (b - a, c - b)
            for a, b, c in combinations_with_replacement(range(len(ticks) + 1), 3)
            if all(lo <= x <= hi for x, (lo, hi) in zip((a, b, c), limits))
        }
        assert pairs
        bounds = [[min(p[i] for p in pairs), max(p[i] for p in pairs)] for i in (0, 1)]
        if bounds[0][0] == 0 and bounds[1][0] == 0:
            continue
        disjoint = bounds[0][1] < bounds[1][0] or bounds[1][1] < bounds[0][0]
        selected.append(
            dict(
                clock=clock,
                named=clock in named,
                limits=limits,
                intervals=bounds,
                disjoint=disjoint,
                equalPossible=any(a == b for a, b in pairs),
                possibilities=sorted(pairs),
            )
        )
    selected.sort(
        key=lambda r: (
            r["disjoint"],
            not r["equalPossible"],
            r["named"],
            max(lo for lo, hi in r["intervals"]),
        ),
        reverse=True,
    )
    return dict(
        setting=setting,
        events=events,
        siteStamps=[stamp[e] for e in events],
        qualifyingClocks=len(selected),
        disjoint=sum(r["disjoint"] for r in selected),
        unequal=sum(not r["equalPossible"] for r in selected),
        best=selected[:3],
        clock0=next((r for r in selected if r["clock"] == 0), None),
    )


def compare(setting, ref, joint, sink):
    old, old_stamp = book_order(ref, sink)
    new, stamp = book_order(joint, sink)
    after_ordinary = set(old)
    marked = [e for e in new if e not in after_ordinary]
    doors = defaultdict(list)
    for e in marked[::2]:
        assert not e[3]
        doors[e[:2]].append(e)
    returns = [pair for rows in doors.values() for pair in pairwise(rows)]
    if not returns:
        return {}, [], []
    before, after = decode(joint, sink)
    words = {int(u): bytes.fromhex(b["words"]) for u, b in joint.items()}
    dark_words = {int(u): bytes.fromhex(b["words"]) for u, b in ref.items()}
    prefix = {u: common_prefix(w, dark_words.get(u, b"")) for u, w in words.items()}
    clocks = set()
    same_prefix = set()
    for e in old:
        if not e[3]:
            continue
        u, en, cr = stamp[e]
        v, old_en, old_cr = old_stamp[e]
        assert u == v
        offset = ref[str(u)]["credit"] + ref[str(u)]["debit"]
        if (
            cr == old_cr
            and words[u][en - offset - 1] == dark_words[u][old_en - offset - 1]
        ):
            clocks.add(e)
            if en == old_en and en - offset <= prefix[u]:
                same_prefix.add(e)
    totals = defaultdict(Counter)
    candidates = []
    named = {0, ref["0"]["near"][1]}
    for first, last in returns:
        payer, door = first[:2]
        payee = joint[str(payer)]["near"][door]
        assert payee != sink
        for role, flag in (("issue", 0), ("receipt", 1)):
            start, finish = (*first[:3], flag), (*last[:3], flag)
            later = reachable(after, start)
            earlier = reachable(before, finish)
            assert finish in later
            ticks = sorted(clocks & later & earlier, key=lambda e: stamp[e])
            s = totals[role]
            tick_counts = Counter()
            chains = defaultdict(list)
            for e in ticks:
                u, entry, credit = stamp[e]
                tick_counts["matched"] += 1
                if u in named:
                    tick_counts["named"] += 1
                if e in same_prefix:
                    tick_counts["identicalPrefix"] += 1
                    if u not in {payer, payee, setting["donor"]}:
                        tick_counts["outsidePrefix"] += 1
                        chains[u].append((credit, e))
                    if u in named:
                        tick_counts["namedPrefix"] += 1
            s["intervals"] += 1
            for typ in (
                "matched",
                "named",
                "identicalPrefix",
                "outsidePrefix",
                "namedPrefix",
            ):
                s[typ + "Ticks"] += tick_counts[typ]
                s[typ + "Intervals"] += tick_counts[typ] > 0
            duo = False
            for u, entries in chains.items():
                longest = run = 1
                for (a, _), (b, _) in pairwise(entries):
                    run = run + 1 if b == a + 1 else 1
                    longest = max(longest, run)
                duo |= longest >= 2
                candidates.append(
                    dict(
                        setting=setting,
                        role=role,
                        start=start,
                        finish=finish,
                        startStamp=stamp[start],
                        finishStamp=stamp[finish],
                        clock=u,
                        named=u in named,
                        longest=longest,
                        ticks=[dict(ticket=e[:3], stamp=stamp[e]) for _, e in entries],
                    )
                )
            s["outsideConsecutiveIntervals"] += duo
    triples = []
    for (u, k), rows in doors.items():
        for a, b, c in zip(rows, rows[1:], rows[2:]):
            for receipt in (0, 1):
                events = [(*e[:3], receipt) for e in (a, b, c)]
                triples.append(
                    train(
                        setting,
                        events,
                        same_prefix,
                        stamp,
                        before,
                        after,
                        named,
                        {u, joint[str(u)]["near"][k], setting["donor"]},
                    )
                )
    return totals, candidates, triples


def run():
    overall = {}
    for name, trials in groups():
        summary = defaultdict(Counter)
        all_candidates = []
        trains = []
        n = 0
        for setting, ref, joint, sink in trials:
            counters, candidates, triples = compare(setting, ref, joint, sink)
            n += 1
            for role, s in counters.items():
                summary[role].update(s)
            all_candidates.extend(candidates)
            trains.extend(triples)
        ranked = sorted(
            all_candidates,
            key=lambda x: (x["longest"], len(x["ticks"]), x["named"]),
            reverse=True,
        )
        overall[name] = dict(
            flights=n,
            counts=summary,
            trains=trains,
            best=ranked[:3],
            bestNamed=next((v for v in ranked if v["named"]), None),
        )
    return overall


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    report = run()
    raw = json.dumps(report, indent=2) + "\n"
    target = HERE / "results.json"
    if args.record:
        target.write_text(raw)
    assert target.read_text() == raw
    for name, r in report.items():
        print(name, r["counts"], r["best"][:1])
