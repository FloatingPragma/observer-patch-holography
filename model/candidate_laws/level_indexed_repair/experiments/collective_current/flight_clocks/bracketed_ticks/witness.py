"""Verify two clock comparisons directly from their compact words (standard library)."""

import argparse
from collections import Counter, defaultdict, deque
from graphlib import TopologicalSorter, CycleError
from itertools import combinations_with_replacement, pairwise
import json
import gzip
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(raw):
    """Name events by their observer and local book version."""
    debits = {}
    intakes = {}
    parents = {}
    credits = {}
    amounts = {}
    local = {}
    for name, book in raw.items():
        u = int(name)
        opening = book["credit"] + book["debit"]
        sent = list(book["sent"])
        seen = Counter()
        cr = book["credit"]
        for j, word in enumerate(bytes.fromhex(book["words"]), opening + 1):
            e = (u, j)
            parents[e] = [] if j == opening + 1 else [(u, j - 1)]
            op = word % 8
            if op < 3:
                sent[op] += 1
                key = (u, op, sent[op])
                debits[key] = e
            else:
                p = book["priority"][op - 3]
                parent = raw[str(p)]
                k = parent["near"].index(u)
                seen[p, k] += 1
                key = (p, k, parent["sent"][k] + seen[p, k])
                cr += 1
                intakes[key] = e
            credits[e] = cr
            amounts[e] = word
            local[e] = key
    for key, e in intakes.items():
        earlier = debits[key]
        assert amounts[e] // 8 == amounts[earlier] // 8
        parents[e].append(earlier)
    return debits, intakes, parents, credits, amounts, local


def path(before, first, last):
    """Shortest comparison certifying precedence, using only actual local records."""
    trail = {last: None}
    todo = deque([last])
    while first not in trail and todo:
        cur = todo.popleft()
        for prev in before[cur]:
            if prev not in trail:
                trail[prev] = cur
                todo.append(prev)
    if first not in trail:
        return []
    chain = [first]
    while chain[-1] != last:
        chain.append(trail[chain[-1]])
    # Same-observer spans use local order. The endpoint names of each jump
    # always name the issue and intake of a single matched ticket.
    result = [chain[0]]
    for event in chain[1:]:
        if len(result) >= 2 and result[-2][0] == result[-1][0] == event[0]:
            result[-1] = event
        else:
            result.append(event)
    return result


def sources(parents, local, debits, initial, delayed):
    """Exact possible grant origins for one payment, considered one origin at a time."""
    at = defaultdict(set)
    stock = Counter(initial)
    for u in initial:
        at[u].add(u)
    funds = {}
    for u, j in TopologicalSorter(parents).static_order():
        payment = local[u, j]
        if debits[payment] == (u, j):
            assert stock[u] > 0
            funds[payment] = sorted(at[u])
            stock[u] -= 1
            if not stock[u]:
                at[u].clear()
        else:
            stock[u] += 1
            at[u].update(funds[payment])
        if delayed == (u, j):
            stock[u] += 1
            at[u].add(u)
    assert sum(stock.values()) == 0
    return funds


def positions(parents, cuts, ticks):
    # Re-enroll each possible placement of the three observed returns among
    # the owner's ticks. A cycle rejects a comparison that the books forbid.
    feasible = []
    for positions in combinations_with_replacement(range(len(ticks) + 1), 3):
        deps = {e: p.copy() for e, p in parents.items()}
        for e, i in zip(cuts, positions):
            if i:
                deps[e].append(ticks[i - 1])
            if i < len(ticks):
                deps[ticks[i]].append(e)
        try:
            tuple(TopologicalSorter(deps).static_order())
        except CycleError:
            continue
        feasible.append(positions)
    return sorted({(b - a, c - b) for a, b, c in feasible})


def compare(dark, joint, initial, delayed, clock, three):
    _, dark_intakes, _, dark_credit, dark_bytes, _ = decode(dark)
    debits, intakes, parents, credit, words, local = decode(joint)
    possible = sources(parents, local, debits, initial, delayed)
    ticks = []
    for k, e in sorted(intakes.items(), key=lambda item: item[1]):
        if e[0] == clock and k in dark_intakes:
            mate = dark_intakes[k]
            if mate == e and dark_credit[mate] == credit[e]:
                assert all(
                    words[clock, j] == dark_bytes[clock, j]
                    for j in range(
                        joint[str(clock)]["debit"] + joint[str(clock)]["credit"] + 1,
                        e[1] + 1,
                    )
                )
                ticks.append(e)
    report = {}
    for role, lookup in (("issue", debits), ("receipt", intakes)):
        cuts = [lookup[k] for k in three]
        paths = []
        for a, b in pairwise(cuts):
            interior = [t for t in ticks if path(parents, a, t) and path(parents, t, b)]
            if interior:
                paths.append(
                    dict(
                        interval=[a, b],
                        ticks=[
                            dict(
                                entry=t,
                                ticket=local[t],
                                credit=credit[t],
                                possibleGrantSites=possible[local[t]],
                            )
                            for t in interior
                        ],
                        first=path(parents, a, interior[0]),
                        last=path(parents, interior[-1], b),
                    )
                )
        report[role] = dict(
            returns=[dict(entry=c, credit=credit[c], ticket=local[c]) for c in cuts],
            possibleMatchedTickCounts=positions(parents, cuts, ticks),
            causalCertificates=paths,
        )
    return dict(
        clock=clock, postopeningClockTickets=[local[t] for t in ticks], readings=report
    )


def run():
    f = read(HERE.parent / "held-forecast.json.gz")
    h = read(HERE.parent / "held-flights.json.gz")

    def suffix(words):
        return {u: dict(b, words=words.get(u, "")) for u, b in f["opening"].items()}

    joint = next(row["joint"] for row in h["scans"] if row["source"] == 19)
    whole = compare(
        suffix(f["reference"]),
        suffix(joint),
        [0, 1, 8, 19],
        None,
        11,
        [(19, 0, j) for j in (33, 34, 35)],
    )
    p = read(HERE.parents[2] / "flight_detection/books.json.gz")["arms"]
    patch = compare(
        p["reference-shut"]["local"],
        p["reference-51"]["local"],
        [49, 72],
        (51, 3483),
        0,
        [(51, 2, j) for j in (582, 583, 584)],
    )
    return dict(whole=whole, patch=patch)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    r = run()
    raw = json.dumps(r, indent=2) + "\n"
    target = HERE / "witness.json"
    if args.record:
        target.write_text(raw)
    assert target.read_text() == raw
    for k, row in r.items():
        for role, v in row["readings"].items():
            print(
                k,
                role,
                v["possibleMatchedTickCounts"],
                [
                    [(t["credit"], t["possibleGrantSites"]) for t in p["ticks"]]
                    for p in v["causalCertificates"]
                ],
            )
