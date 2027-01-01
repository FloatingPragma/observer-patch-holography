"""Project complete paid paths back into the 85 retained journals."""

from collections import Counter, defaultdict
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "flight.py"))
A, B, C, U, V = (F[k] for k in "ABCUV")
CORE = {A, B, C, U, V, (-1, -1), (-2, -1)}
LAB = F["BASE"]["PATTERN"]["LAB"]["LAB"]


def capture(q, desc, reverse, archive, mirror):
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    from engine import Settlement

    # Keep the native opening used for the A–B registration.
    openings = []

    def remember(base, a, b):
        trial, remap = registration(base, a, b)
        openings.append(trial)
        return trial, remap

    design = (202, 1, desc, 4, q)
    pairs, words = LAB["capture"](mirror, remember, design, reverse, (A,))
    if desc:
        _, expected, marks, wider = archive[design]
        assert words == expected and pairs[0][0] == (wider[0] if reverse else marks[0][0])
    opening, = openings
    bank = Settlement(opening).advance(limit=LAB["STOP"], reverse=reverse)
    _, sites, keep, dist, _ = LAB["panel"](202, 1, reverse)
    index = {h: i for i, h in enumerate(opening.names)}
    retain = {2 * index[sites[x]] + dist[sites[x]] % 2: x for x in keep}
    assert [bank.words(h).tobytes().hex() for h in retain] == words
    logs = {}
    for h in range(opening.sink):
        if not opening.active[h]:
            assert bank.credit[h] == bank.debit[h] == 0
            continue
        peers = [int(v) for v in (*opening.near[h], *opening.priority[h])]
        logs[h] = [(peers[b & 7], (b & 7) >= 3) for b in bank.words(h).tobytes()]
    bank.advance(reverse=reverse)
    assert bank.settled and bank.fingerprint() == pairs[0][0]
    return project(retain, logs, opening.sink)


def project(retain, logs, sink):
    """Eliminate the exterior between first exit and next re-entry."""
    sends, arrivals, credits = {}, {}, {}
    for x, word in logs.items():
        count = Counter()
        n = 0
        for i, (y, incoming) in enumerate(word):
            count[y, incoming] += 1
            if incoming:
                n += 1
                arrivals[y, x, count[y, True]] = (x, i)
            elif y != sink:
                sends[x, y, count[y, False]] = (x, i)
            if x in retain:
                credits[x, i] = n
    assert sends.keys() == arrivals.keys() and len(credits) == 4845
    source = {arrivals[k]: v for k, v in sends.items()}
    delivery = {v: k for k, v in source.items()}
    bits = {event: 1 << i for i, event in enumerate(credits)}
    core = sum(b for (x, i), b in bits.items() if retain[x] in CORE)

    @cache
    def outside(x, i):
        if i < 0:
            return {}
        if x in retain:
            return {(x, i): 0}
        earlier = outside(x, i - 1)
        if (x, i) not in source:
            return earlier
        result = earlier.copy()
        for start, d in outside(*source[x, i]).items():
            result[start] = max(result.get(start, 0), d + 1)
        return result

    returns = defaultdict(dict)
    for end, sender in source.items():
        if end[0] in retain and sender[0] not in retain:
            returns[end] = {start: d + 1 for start, d in outside(*sender).items()}

    @cache
    def past(x, i, full):
        if i < 0:
            return 0
        prior = past(x, i - 1, full)
        if (x, i) in returns:
            if full:
                for u, j in returns[x, i]:
                    prior |= past(u, j, full)
        elif (x, i) in source:
            prior |= past(*source[x, i], full)
        return prior | bits[x, i]

    extra = Counter()
    for event, bit in bits.items():
        gained = past(*event, True) & ~past(*event, False)
        if bit & core:
            assert not gained & core
        extra[retain[event[0]]] += gained.bit_count()

    # Before an exit, use either the last local credit or the most recent
    # event dated under a common flight d on internal payments.
    longest, fixed = {}, set()
    for end, departures in returns.items():
        y, j = retain[end[0]], credits[end]
        for (x, pos), length in departures.items():
            assert retain[x] != B
            i = credits[x, pos]
            if i:
                key = (retain[x], i, y, j)
                longest[key] = max(longest.get(key, 0), length)
            for k in range(pos - 1, -1, -1):
                if (x, k) in source:
                    fixed.add((retain[x], credits[x, k], y, j, 0))
                    break
                dest = delivery.get((x, k))
                if dest in credits:
                    fixed.add((retain[dest[0]], credits[dest], y, j, -1))
                    break
    past.cache_clear()
    outside.cache_clear()
    return longest, fixed, sum(extra.values()), extra[U]


def replay(script, key, extra, expected):
    """Pass the extra inequalities to each original integer witness check."""
    test = run_path(str(HERE / script))
    solve = test[key]["witness"]
    count = 0

    def extended(edges, *args, **kwargs):
        nonlocal count
        solve(edges | extra, *args, **kwargs)
        count += 1

    test[key]["witness"] = extended
    test["check"]()
    assert count == expected


def check():
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    archive = {tuple(r[0]): r for r in json.loads(gzip.decompress(LAB["TRAIN"].read_bytes()))}
    floor = run_path(str(HERE / "offsets.py"))["FLOOR"]
    totals = {19: (66981, 184), 22: (68786, 182), 25: (66503, 178), 28: (68310, 170)}
    weighted, equal = set(), set()
    for q, desc in [(q, True) for q in F["BASE"]["MASKS"]] + [(28, False)]:
        result = capture(q, desc, False, archive, mirror)
        assert result == capture(q, desc, True, archive, mirror)
        longest, fixed, total, at_u = result
        print(q, "decreasing" if desc else "increasing", "added orders", total, "at U", at_u)
        if desc:
            assert (total, at_u) == totals[q]
            # Both origin choices in offsets.py index the rim by trial.
            assert all(x not in (A, B, C) and y not in (A, B, C) for x, _, y, _ in longest)
            assert len(longest) == 10037 and max(longest.values()) == 36
            weighted.update(((q, x), i, (q, y), j, n * floor)
                            for (x, i, y, j), n in longest.items())
            equal.update((F["station"](q, x), i, F["station"](q, y), j, s)
                         for x, i, y, j, s in fixed)
        else:
            assert (total, at_u) == (64686, 161)
            replay("priority.py", "F", {(x, i, y, j, 0) for x, i, y, j in longest}, 2)
    replay("offsets.py", "F", weighted, 16)
    replay("optical.py", "F", equal, 6)
    replay("all_periods.py", "FLIGHT", equal, 3)
    replay("all_contacts.py", "F", equal, 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print("39 assignments checked with exterior paths")
