"""Date individual incoming payments. No exposure or service indices are read."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
clock = runpy.run_path(str(HERE.parent / "clocks.py"))
RETURN = (33, 24, (33,), 33)


def cases():
    return [(1477, False, "split", flag) for flag in (True, False)] + list(
        product(range(68000, 68016), (False, True), ("funded", "control"), (False, True))
    )


def records():
    raw = gzip.decompress((HERE / "tickets.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "0b9cfd1862964a180f040c8246f2a8963f0145e9925a994605700d20765d1fa3"
    for case, (config, digest, sites) in zip(cases(), json.loads(raw), strict=True):
        assert tuple(config) == case and len(bytes.fromhex(digest)) == 32
        assert set(map(int, sites)) == set(range(38))
        yield case, {int(h): site for h, site in sites.items()}


def network(sites):
    """One vertex per receipt. Compare the full word on every internal contact."""
    ingoing, outgoing = defaultdict(list), defaultdict(list)
    adj = {}
    for h, (near, priority, words) in sites.items():
        batch = []
        sent = 0
        for word in bytes.fromhex(words):
            slot, mark = word & 7, word >> 3
            if slot >= 3:
                if sent:
                    batch = []
                    sent = 0
                assert slot < 6 and priority[slot - 3] >= 0
                p = priority[slot - 3]
                assert p not in {u[0] for u in batch}
                payments = ingoing[p, h]
                payments.append(mark)
                u = (p, h, len(payments))
                adj[u] = []
                batch.append(u)
                continue
            k = near[slot]
            payments = outgoing[h, k]
            events = tuple(batch) if sent < 3 else ()
            payments.append((mark, events))
            sent += 1
    for h, k in ingoing.keys() | outgoing.keys():
        if h not in sites or k not in sites:
            continue
        for n, (payload, (mark, events)) in enumerate(
                zip(ingoing[h, k], outgoing[h, k], strict=True), 1):
            assert payload == mark
            v = (h, k, n)
            payers = tuple(sorted(u[0] for u in events))
            for u in events:
                key = (u[0], h, payers, k)
                adj[u].append((v, key, 1))
                adj[v].append((u, key, -1))
    return adj


def contacts(sites):
    """All possible delay classes, including every subset containing the first payer."""
    index, wires = {}, set()
    for h, (near, _, _) in sites.items():
        peers = sorted(set(near) & sites.keys())
        for p in peers:
            wires.add((p, h))
            for mask in product((False, True), repeat=len(peers)):
                group = tuple(q for q, seen in zip(peers, mask) if seen)
                if p in group:
                    for k in peers:
                        index[p, h, group, k] = len(index)
    reach = {min(wires)}
    for _ in range(len(wires)):
        reach.update((h, k) for p, h, _, k in index if (p, h) in reach)
        if reach == wires:
            break
    assert reach == wires and all((v, u) in wires for u, v in wires)
    return index, len(wires)


def extend(adj, index, basis):
    """Signed path lengths over the integers and cycle equations modulo two."""
    parity, length = {}, {}
    for root in adj:
        if root in parity:
            continue
        parity[root] = length[root] = 0
        queue = [root]
        for u in queue:
            for v, key, sign in adj[u]:
                proposed = parity[u] ^ (1 << index[key])
                if v not in parity:
                    parity[v] = proposed
                    length[v] = length[u] + sign
                    queue.append(v)
                else:
                    assert length[v] == length[u] + sign
                    if sign == 1:
                        clock["add_row"](basis, proposed ^ parity[v])


def calibration():
    basis = {}
    occurrences = 0
    for i, (_, sites) in enumerate(clock["records"]()):
        if i == 0:
            index, n = contacts(sites)
            graph = {h: site[0] for h, site in sites.items()}
        assert {h: site[0] for h, site in sites.items()} == graph
        adj = network(sites)
        extend(adj, index, basis)
        # A second exact null direction before the designed comparison.
        # All signed sums of this one column vanish, even over the integers.
        indicator = {u: [(v, key, sign if key == RETURN else 0)
                         for v, key, sign in arcs] for u, arcs in adj.items()}
        clock["label"](indicator)
        occurrences += sum(s == 1 for arcs in indicator.values() for _, _, s in arcs)
    before = len(basis)
    after = []
    for case, sites in records():
        if case[2] != "split":
            break
        assert {h: site[0] for h, site in sites.items()} == graph
        adj = network(sites)
        enabled = case[3]
        # Both routes start at ticket 20 -> 33 #1 and end at 33 -> 20 #2.
        start, end = (20, 33, 1), (33, 20, 2)
        for k in (20, 24):
            mid = (33, k, 1)
            back = (k, 33, 2 if k == 20 else 1)
            assert (mid, (20, 33, (20,), k), 1) in adj[start]
            if enabled:
                assert (back, (33, k, (33,), 33), 1) in adj[mid]
                assert (end, (k, 33, (20, 24), 20), 1) in adj[back]
            elif k == 24:
                assert (back, (33, k, (33,), 33), 1) not in adj[mid]
        test = basis.copy()
        extend(adj, index, test)
        if not enabled:
            clock["label"]({u: [(v, k, s if k == RETURN else 0)
                                for v, k, s in arcs] for u, arcs in adj.items()})
        after.append(len(test))
    return len(index), n, occurrences, before, *after


def predict(sites, h, slots):
    """Date the endpoint tickets without using any other group's words."""
    group = clock["subset"](sites, clock["ZONES"][h])
    assert 0 not in group
    dates = clock["label"](network(group))
    root, t = dates[0, h, slots[0]]
    for n in slots[1:]:
        ref, after = dates[0, h, n]
        if ref != root:
            yield None
        else:
            assert after > t and (after - t) % 2 == 0
            yield (after - t) // 2


def offers(source, a, b):
    return [(e[a], e[b]) for e in clock["broadcasts"](source) if a in e and b in e]


def earlier():
    totals, example = Counter(), None
    for setting, sites in clock["records"](held=True):
        for a, b in ((3, 5), (3, 11), (11, 5)):
            order = offers(sites[0], a, b)
            if len(order) < 2:
                totals["short"] += 1
                continue
            left, right = zip(*order)
            x = list(predict(sites, a, left))
            y = list(predict(sites, b, right))
            if setting == (31001, 2, False) and (a, b) == (3, 5):
                example = (order[:2], x[0], y[0])
            for i, j in zip(x, y, strict=True):
                if i is not None and j is not None:
                    assert i == j
                    totals["both"] += 1
                else:
                    totals["neither" if i is None and j is None else "one"] += 1
    return totals, example


def receiving_delay():
    """Local receipt delay can change even though the issue intervals stay fixed."""
    _, sites = next((cfg, s) for cfg, s in clock["records"](held=True)
                    if cfg == (31001, 2, False))
    adj = network(sites)
    labels = clock["label"](adj)
    # Identify the target intake from its own words, including initial payments.
    offset = {}
    seen = Counter()
    for issue, peers in clock["groups"](sites[3]):
        if not issue:
            for p in peers:
                seen[p] += 1
                offset[p, 3, seen[p]] = int(peers == (0, 6))
    # Twice the time unit per passage. All passage delays stay positive.
    for u, links in adj.items():
        for v, _, sign in links:
            assert 2 + sign * (offset.get(v, 0) - offset.get(u, 0)) > 0
    counts = []
    for h, n in ((3, 2), (5, 1)):
        u, v = (0, h, n), (0, h, n + 1)
        assert labels[u][0] == labels[v][0]
        nominal = 2 * (labels[v][1] - labels[u][1])
        counts.append((nominal, nominal + offset.get(v, 0) - offset.get(u, 0)))
    return counts


def counts(site):
    """Only 5's book. An intake's reference payment counts even if it is sorted last."""
    hits = {}
    pulse = credit = target = intake = 0
    for issue, payers in clock["groups"](site):
        if issue:
            continue
        if intake == 10:
            break
        intake += 1
        pulse += 16 in payers
        if 0 in payers:
            target += 1
            hits[target] = (pulse, credit + payers.index(0) + 1)
        credit += len(payers)
    return hits, pulse, intake


def score():
    groups = {"funded": Counter(), "control": Counter()}
    answers = defaultdict(dict)
    for (seed, reverse, mode, central), sites in records():
        if mode == "split":
            continue
        record = groups[mode]
        order = offers(sites[0], 3, 5)
        record["runs"] += 1
        if len(order) < 2:
            record["short"] += 1
            continue
        forecasts = list(predict(sites, 3, [s for s, _ in order]))
        readings, pulses, size = counts(sites[5])
        if mode == "funded":
            assert pulses == size == 10
        start = order[0]
        for finish, guess in zip(order[1:], forecasts, strict=True):
            record["total"] += 1
            if finish[1] not in readings:
                record["outside"] += 1
                continue
            if guess is None:
                record["unlinked"] += 1
                continue
            x, y = readings[start[1]], readings[finish[1]]
            actual = y[0] - x[0]
            record["tested"] += 1
            record["credit"] += y[1] - x[1] != guess
            record["miss"] += actual != guess
            if mode == "funded":
                assert actual == guess
                answers[seed, reverse, start, finish][central] = actual
    shared = {key: (row[False], row[True]) for key, row in answers.items() if len(row) == 2}
    changes = Counter(y - x for x, y in shared.values())
    return groups, changes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(calibration())
    print(earlier())
    print(score())
