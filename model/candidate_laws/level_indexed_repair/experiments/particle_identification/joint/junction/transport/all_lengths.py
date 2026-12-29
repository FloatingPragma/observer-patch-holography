"""An all-length obstruction from local payments on the calibrated Level 202 chart."""

from collections import Counter, defaultdict, deque
from functools import cache
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2] / "charge"
calibration = runpy.run_path(str(CHARGE / "neighbourhood/check.py"))
contacts = calibration["contacts"]
working = calibration["working"]


def neighbourhood(weights):
    # A nonzero change requires a nonzero stock weight here or next door.
    possible = set(weights)
    possible.update(v for u in weights for v in contacts(u) if working(v))
    region = possible.copy()
    for _ in range(2):
        region |= {v for u in region for v in contacts(u) if working(v)}

    # Bound even the incoming counts on the open rim. No missing book is
    # treated as a vacancy or as a collector.
    distance = {u: 1 for u in region if any(not working(v) for v in contacts(u))}
    queue = deque(distance)
    while queue:
        u = queue.popleft()
        for v in contacts(u):
            if v in region and v not in distance:
                distance[v] = distance[u] + 1
                queue.append(v)
    assert distance.keys() == region
    return sorted(possible), sorted(region), 2 * max(distance.values())


def patterns(bound, sign, weight, neighbours, role):
    """All local count triples. Role is +1 at S, -1 at W and 0 elsewhere."""
    for total in range(3 * bound + 1):
        for first in range(3 if total % 3 else 1):
            sent = tuple(total // 3 + int((i - first) % 3 < total % 3) for i in range(3))
            # The signed balance depends only on the total received and
            # the recipients of the outgoing payments. -1 denotes a drain.
            paid = sum(n * q for n, q in zip(sent, neighbours))
            if (sign * role + weight * (total - role) - paid) % 3:
                continue
            for delta in product((-1, 0, 1), repeat=3):
                if sum(delta) != -role:
                    continue
                got = tuple(x + y for x, y in zip(sent, delta))
                if min(got) < 0 or max(got) > bound:
                    continue
                if any(q == -1 and (x or y) for q, x, y in zip(neighbours, sent, got)):
                    continue
                yield tuple(zip(sent, got))


@cache
def table(bound, sign, weight, neighbours, roles):
    """Index the same set of rows by role and by each door's two counts."""
    by_role = defaultdict(int)
    by_door = [defaultdict(int) for _ in range(3)]
    bit = 1
    for role in roles:
        for row in patterns(bound, sign, weight, neighbours, role):
            by_role[role] |= bit
            for door, pair in enumerate(row):
                by_door[door][pair] |= bit
            bit <<= 1
    return dict(by_role), tuple(map(dict, by_door))


def support(here, there):
    """Which rows across this contact agree with some remaining local row?"""
    pairs = [(rows, there[b, a]) for (a, b), rows in here.items() if (b, a) in there]

    @cache
    def allowed(domain):
        result = 0
        for local, remote in pairs:
            if domain & local:
                result |= remote
        return result

    return allowed


def compare(weights, sign, targets, region, bound, sources):
    """Keep local candidates separate from realizable walks."""
    index = {v: i for i, v in enumerate(region)}

    def options(u):
        roles = [0]
        if u in targets:
            roles.append(-1)
        if u in sources:
            roles.append(1)
        q = tuple(weights.get(v, 0) if working(v) else -1 for v in contacts(u))
        return table(bound, sign, weights.get(u, 0), q, tuple(roles))

    roles, doors = zip(*(options(u) for u in region))
    edges = [[] for _ in region]
    for i, u in enumerate(region):
        for a, v in enumerate(contacts(u)):
            if v in index:
                j, b = index[v], contacts(v).index(u)
                edges[i].append((j, support(doors[i][a], doors[j][b])))

    def prune(domains, pending):
        while pending:
            i = pending.pop()
            if not domains[i]:
                return False
            for j, compatible in edges[i]:
                keep = domains[j] & compatible(domains[i])
                if not keep:
                    return False
                if keep != domains[j]:
                    domains[j] = keep
                    pending.append(j)
        return True

    def assign(previous, role, owner):
        domains = previous.copy()
        pending = []
        for i, by_role in enumerate(roles):
            rows = by_role.get(role, 0)
            domains[i] &= rows if i == owner else ~rows
            if domains[i] != previous[i]:
                pending.append(i)
        return domains if prune(domains, pending) else None

    def feasible(domains):
        # Split on weighted books first, then on the smallest remaining domain.
        choices = [(region[i] not in weights, d.bit_count(), i)
                   for i, d in enumerate(domains) if d.bit_count() > 1]
        if not choices:
            return True
        _, _, i = min(choices)
        rest = domains[i]
        while rest:
            trial = domains.copy()
            trial[i] = rest & -rest
            rest -= trial[i]
            if prune(trial, [i]) and feasible(trial):
                return True
        return False

    initial = [sum(row.values()) for row in roles]
    assert prune(initial, list(range(len(region))))
    counts = Counter()
    possible, complete_turn = set(), set()
    for s in sorted(sources):
        start = assign(initial, 1, index[s])
        for w in targets:
            if w == s:
                continue
            if start is None or not start[index[w]] & roles[index[w]].get(-1, 0):
                counts["origin"] += 1
                continue
            both = assign(start, -1, index[w])
            if both is None:
                counts["destination"] += 1
                continue
            if feasible(both):
                possible.add((s, w))
                # Did the source use all three doors in ANY compatible table?
                trial = both.copy()
                for door in doors[index[s]]:
                    trial[index[s]] &= sum(rows for (sent, _), rows in door.items() if sent)
                if prune(trial, [index[s]]) and feasible(trial):
                    complete_turn.add((s, w))
                continue
            counts["split"] += 1
    return counts, possible, complete_turn


def solve(weights, sign, targets, region, bound):
    sources = {s for s in weights if weights[s] == sign}
    counts, possible, _ = compare(weights, sign, targets, region, bound, sources)
    assert not possible, possible
    return counts


def main():
    data = json.loads(gzip.decompress((CHARGE / "books.json.gz").read_bytes()))
    weights, _ = calibration["calibrate"](data)
    assert Counter(weights.values()) == {1: 18, 2: 18}
    targets, region, bound = neighbourhood(weights)
    assert (len(targets), len(region), bound) == (85, 148, 24)
    for sign in (1, 2):
        counts = solve(weights, sign, targets, region, bound)
        assert sum(counts.values()) == 18 * 84
        print("Sign", sign, "excluded", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
