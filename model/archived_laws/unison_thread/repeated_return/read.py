"""Require a material return and two identified active hand markers."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import json

import numpy as np

from .. import law
from ..ranging import packet, census, read

HERE = Path(__file__).parent
EARLY = 75


def rows(key):
    return select(*packet.read(key))


def select(words, peers, wins, edges):
    table = read.Contacts(words, peers, wins, edges)
    asks = law.trigger(words)
    stages = Counter()
    complete = []
    found, _ = census.forward(words, peers, wins, edges)
    if census.backward(words, peers, edges) != found:
        raise ValueError("disputed first hand")
    for a, m, b, q, t, d, r, s in sorted(found):
        stages["relay_clock"] += 1
        mb = table.find(m, b, s)
        how, i = table.until(m, q, mb + 1, 3 * table.last)
        if how != "move" or table.peers[m, i] != a:
            continue
        u = i // 3 + 1
        am = table.find(a, m, u)
        stages["returned"] += 1
        if not asks[d - 1, a]:
            continue
        stages["A_reset"] += 1
        c = table.c[a, 3 * d : am]
        if np.any(c // 27 != 1) or np.any(c // 3 % 3 != 1):
            continue
        stages["A_quiet"] += 1
        c = table.c[m, i + 1 : 3 * u]
        if not asks[u - 1, m] or np.any(c // 3 % 3 != 1):
            continue
        stages["paired"] += 1
        tag = (a, m, b, q, d, r, s, u)
        for f, w, z in ((a, d, m), (m, r, b), (b, s, m), (m, u, a)):
            if table.c[f, table.find(f, z, w)] != (68 if q == 1 else 12) or table.c[
                z, table.find(z, f, w)
            ] != (52 if q == 1 else 28):
                raise ValueError("ambiguous transfer")
        if not asks[r - 1, m] or not asks[s - 1, b]:
            raise ValueError("missing initial signs")
        # First contact at M with the intended next home after each receipt.
        e = int(table.find(m, b, d) < table.find(m, a, d))
        inward = int(table.find(m, a, s) < mb)
        if r < d + e or u < s + inward:
            raise ValueError("retrograde connection")
        complete.append((tag, (e, inward)))
    return complete, dict(stages), (words, peers, edges)


def summary(records):
    groups = defaultdict(list)
    timing = Counter()
    totals = Counter()
    seen = Counter()
    for (a, m, b, q, d, r, s, u), (e, inward) in records:
        groups[(a, m, b)].append((q, d, r, s, u, e, inward))
        timing[(r - d, s - r, u - s)] += 1
        seen[(b, s)] += 1
        seen[(m, u)] += 1
        totals["first_both"] += int(r - d == e and u - s == inward)
        totals["same_label_both"] += int(r == d and u == s)
        totals["early"] += int(u <= EARLY)
    matched = []
    for route, paths in groups.items():
        for x, y in combinations(sorted(paths, key=lambda p: p[1]), 2):
            p, d, r, s, u, e, inward = x
            q, D, R, S, U, E, L = y
            totals["pairs"] += 1
            totals["same_q"] += p == q
            totals["different_wait"] += s - r != S - R
            totals["disjoint"] += D > u
            same = (r - d, u - s) == (R - D, U - S)
            totals["same_delays"] += same
            totals["same_q_delays"] += same and p == q
            totals["same_q_delays_new_wait"] += same and p == q and s - r != S - R
            matched.append((route, x, y))
    return dict(
        totals,
        unique_answers=len(seen),
        reused=sum(c - 1 for c in seen.values()),
        routes=len(groups),
        repeated_routes=sum(len(v) > 1 for v in groups.values()),
        histogram=[[*k, v] for k, v in sorted(timing.items())],
        matched=matched,
    )


def report():
    data = {}
    for key in packet.keys():
        records, stages, _ = rows(key)
        data[key] = dict(stages=stages, **summary(records))
    return dict(
        packet=packet.archive.digest(packet.VIEW / "hashes.json"),
        plan=packet.archive.digest(HERE / "PLAN.md"),
        starts=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
