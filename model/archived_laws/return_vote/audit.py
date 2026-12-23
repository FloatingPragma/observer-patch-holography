"""Read delivered words first. Audit the separate precommit trace by rational bounds."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt, log2, sqrt

from .law import vertices as vectors

d = 1 / sqrt(5)


def packed(slots):
    left, right = slots
    assert left == right
    return tuple(map(tuple, left))


def contrast(u, v):
    x = y = 0
    for a, b in zip(vectors[u], vectors[v], strict=True):
        s = (a * b > 0) - (a * b < 0)
        x += s * (abs(a * b) in (1, 4))
        y += s * (abs(a * b) in (2, 4))
    assert abs(y) == 1 and x in (0, 2 * y)
    return y if x else y * d


def observer(packet, cal):
    """No proposal code, local frames, trial tags, scheduling clock or private checks."""
    logs = {}
    final = None
    for h, history in packet["journal"].items():
        book = {}
        log = []
        for _, batch in history:
            entries = {tuple(k): cal[packed(packet["slots"][i])] for k, i in batch}
            assert len(entries) == len(batch) and not book.keys() & entries.keys()
            book.update(entries)
            log.append(entries)
        if final is None:
            final = book
        assert final == book
        logs[int(h)] = log
    assert len(final) == len(logs) * 3
    return final, logs


def raw_code(word, f, cal):
    return cal[
        tuple(tuple([col[f.index(j)] for j in range(12)] + [col[12]]) for col in word)
    ]


def read_cycle(logs, a):
    graph = defaultdict(set)
    for additions in logs.values():
        keys = [k for k in additions[0] if k[0] == a]
        if not keys:
            continue
        i, j = keys
        graph[i].add(j)
        graph[j].add(i)
    assert all(len(v) == 2 for v in graph.values())
    k = min(graph)
    order = [k, min(graph[k])]
    while True:
        (new,) = graph[order[-1]] - {order[-2]}
        if new == k:
            break
        assert new not in order
        order.append(new)
    assert len(order) == len(graph) in (5, 6)
    return order


P = 10**34
G = (P + isqrt(5 * P * P)) // 2
assert (2 * G - P) ** 2 < 5 * P * P < (2 * (G + 1) - P) ** 2


def square(lo, hi):
    return (0 if lo <= 0 <= hi else min(lo * lo, hi * hi), max(lo * lo, hi * hi))


def bounds(bits, ints):
    scale = 1 << bits
    endpoints = [(2 * i - scale, 2 * i + 2 - scale) for i in ints]
    low, high = map(sum, zip(*(square(*x) for x in endpoints), strict=True))
    assert 0 < low <= high <= scale**2
    signs = []
    scores = []
    for axis in vectors:
        mn = mx = 0
        for a, (x, y) in zip(axis, endpoints, strict=True):
            coeff = (G, G + 1) if abs(a) == 2 else ((P,) if a else (0,))
            choices = [c * t * (1 if a > 0 else -1) for c, t in product(coeff, (x, y))]
            mn += min(choices)
            mx += max(choices)
        assert mn * mx > 0
        signs.append(1 if mn > 0 else -1)
        i, j = square(mn, mx)
        scores.append((F(i, high), F(j, low)))
    return (F(low, scale**2), F(high, scale**2)), signs, scores


def winner(raw):
    left, right = [bounds(*v) for v in raw]
    idx = [int(12 * max(a, b) ** 3) for a, b in zip(left[0], right[0], strict=True)]
    assert idx[0] == idx[1] and 0 <= idx[0] < 12
    q = idx[0]
    if left[2][q][0] > right[2][q][1]:
        return q, left[1]
    assert right[2][q][0] > left[2][q][1]
    return q, right[1]


def visible(packet, n, cal):
    final, logs = observer(packet, cal)
    assert len(logs) == n
    totals = defaultdict(Counter)
    cost = {}
    for a in sorted({k[0] for k in final}):
        keys = read_cycle(logs, a)
        m = len(keys)
        stats = totals[m]
        stats["corners"] += 1
        cost[a] = m - log2(1 + 3 ** (1 - m))
        for i, k in enumerate(keys):
            left, right = k, keys[(i + 1) % m]
            (h,) = [h for h, log in logs.items() if left in log[0] and right in log[0]]
            q, x = logs[h][0][left]
            r, y = logs[h][0][right]
            value = contrast(q, r) * x * y
            assert value != -1
            stats["desks"] += 1
            stats["same_axis"] += int(value == 1)
            stats["aligned_free"] += int(value == d)
            stats["opposed_free"] += int(value == -d)
            stats["adjacent"] += int(contrast(q, r) == d)
            stats["adjacent_product_sum"] += int(contrast(q, r) == d) * x * y
    offsets = []
    for log in logs.values():
        seen = set()
        for group in log:
            seen.update(k[0] for k in group)
            offsets.append(sum(cost[a] for a in sorted(seen)))
    return (
        final,
        logs,
        dict(
            first_writes=dict(totals),
            n_prefixes=len(offsets),
            reference_bits=sum(offsets),
        ),
    )


def check(packet, frames, cal):
    n = len(packet["journal"])
    final, logs, stats = visible(packet, n, cal)
    for key, authors, words in packet["local_inputs"]:
        k = tuple(key)
        for h, word in zip(authors, words, strict=True):
            assert raw_code(word, frames[h, k[0]], cal) == logs[h][0][k] == final[k]
    homes = {tuple(k): pair for k, pair, w in packet["local_inputs"]}
    seen = Counter()
    assert set(homes) == set(final)
    assert set(packet["attempts"]) == {str(k[0]) for k in final}
    for a, attempts in packet["attempts"].items():
        outgoing = {g: k for k, (g, h) in homes.items() if str(k[0]) == a}
        old = None
        for j, group in enumerate(attempts, 1):
            entries = {tuple(k): fields for k, *fields in group}
            assert len(entries) == len(outgoing) == len(group)
            ballots = {k: winner(fields[0]) for k, fields in entries.items()}
            qs = {k: q for k, (q, _) in ballots.items()}
            if old is not None:
                seen["questions_changed_on_retry"] += sum(qs[k] != old[k] for k in qs)
                seen["redrawn_questions"] += len(qs)
            old = qs
            obs = {}
            for k, (_, w, v, total, back, choice) in entries.items():
                h = homes[k][1]
                f = frames[h, k[0]]
                r = qs[outgoing[h]]
                q, row = ballots[k]
                assert raw_code(w, f, cal) == (q, row[q])
                assert raw_code(v, f, cal) == (r, row[r])
                x, z = row[q], row[q] * row[r]
                obs[k] = (x, z, total, back, choice)
                seen["audited_ballots"] += 1
            verdict = set()
            for k, (x, z, total, back, choice) in obs.items():
                value = x
                u = k
                for _ in entries:
                    value *= obs[u][1]
                    u = outgoing[homes[u][1]]
                    if u == k:
                        assert value == back
                assert u == k
                partial = 0
                for origin in entries:
                    v0 = obs[origin][0]
                    u = origin
                    for _ in entries:
                        if u == k:
                            break
                        v0 *= obs[u][1]
                        u = outgoing[homes[u][1]]
                    assert u == k
                    partial += v0
                assert total == partial
                assert choice == (0 if back != x else (partial > 0) - (partial < 0))
                verdict.add(
                    "reversal" if back != x else "tie" if not partial else "accept"
                )
            (status,) = verdict
            seen[status] += 1
            assert (j == len(attempts)) == (status == "accept")
        assert all(final[k][0] == v for k, v in qs.items())
        assert all(final[k][1] == obs[k][-1] for k in obs)
    return dict(
        **stats,
        diagnostic=dict(seen),
        at_home_3=[
            [j, page[6, 0]] for j, page in enumerate(logs[3], 1) if (6, 0) in page
        ],
    )
