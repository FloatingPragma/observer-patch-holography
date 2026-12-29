"""Construct clock assignments for the entire paid event graph of each joined shot."""

from collections import Counter, defaultdict
from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent


def graphs(data, key, trial):
    port, iw, n, ow, length, flip, cut = key.split("/")
    inc, line = data["incoming"], data["lines"][port]
    h, f = inc["start"], inc["finish"]
    oh, of = line["gate"], line["finish"]
    near = {int(u): v for u, v in data["near"].items()}
    priority = {int(u): v for u, v in data["priority"].items()}
    if flip == "1":
        priority[f] = priority[f][::-1]
        priority[of] = priority[of][::-1]
    prev = defaultdict(set)
    sent, received = {}, {}
    for site, words in trial["pages"].items():
        u = int(site)
        issue = Counter()
        credit = Counter()
        for i, word in enumerate(bytes.fromhex(words), 1):
            node = u, i
            if i > 1:
                prev[node].add((u, i - 1))
            else:
                prev[node] = set()
            if word < 3:
                v = near[u][word]
                issue[v] += 1
                k = u, v, issue[v]
                sent[k] = node
            else:
                v = priority[u][word - 3]
                credit[v] += 1
                k = v, u, credit[v]
                received[k] = node
    assert sent.keys() == received.keys()
    for key, issue in sent.items():
        prev[received[key]].add(issue)
    # Include both the remote laboratory triggers and the local grant cuts,
    # giving the clock monotonicity test more information than the pages alone.
    trigger = {reason: (u, c + d) for reason, u, c, d in trial["triggers"]}
    for j, (reason, rows) in enumerate(trial["grants"]):
        g = "grant", j
        prev[g] = set()
        if j:
            prev[g].add(("grant", j - 1))
        if reason in trigger:
            prev[g].add(trigger[reason])
        for u, c, d, amount in rows:
            if c + d:
                prev[g].add((u, c + d))
            after = u, c + d + 1
            assert after in prev
            prev[after].add(g)
    coast = (
        (sent[h, inc["science"][1], 1], received[inc["science"][-2], f, 1]),
        (sent[oh, line["signal"][1], 1], received[line["signal"][-2], of, 1]),
    )
    pilots = (
        (sent[h, inc["pilots"][n][1], 1], received[inc["pilots"][n][-2], f, 1]),
        (
            sent[oh, line["pilots"][length][1], 1],
            received[line["pilots"][length][-2], of, 1],
        ),
    )
    return prev, coast, pilots


def ranks(prev):
    top = tuple(TopologicalSorter(prev).static_order())
    rank = {}
    for node in top:
        rank[node] = 1 + max((rank[p] for p in prev[node]), default=-1)
    return rank


def fixed_duration_clock(prev, coast, pilot, ratio):
    rank = ranks(prev)
    (a, b), (c, d) = coast
    assert rank[a] < rank[b] < rank[c] < rank[d]
    # Fix both joined endpoints and the gap between the coasts. The remaining
    # weight two divides freely between the two coast intervals.
    knots = [
        (rank[a], Fraction(0)),
        (rank[b], 2 / (1 + ratio)),
        (rank[c], 1 + 2 / (1 + ratio)),
        (rank[d], Fraction(3)),
    ]

    def stamp(n):
        x = rank[n]
        for (left, start), (right, end) in zip(knots, knots[1:]):
            if left <= x <= right:
                return start + (end - start) * Fraction(x - left, right - left)
        k, K = knots[0] if x < knots[0][0] else knots[-1]
        return K + x - k

    times = {n: stamp(n) for n in rank}
    for n, parents in prev.items():
        assert all(times[p] < times[n] for p in parents)
    assert times[d] - times[a] == 3 and times[c] - times[b] == 1
    assert (times[d] - times[c]) / (times[b] - times[a]) == ratio
    return tuple(times[v] - times[u] for u, v in coast), tuple(
        times[v] - times[u] for u, v in pilot
    )


def common_clock_control(prev, coast):
    # One and the same monotone rate change in all matched copies.
    # Rank here is an order embedding used to construct a rival, never a clock reading.
    rank = ranks(prev)
    (a, b), (c, d) = coast
    x = {n: r - rank[a] for n, r in rank.items()}
    assert x[b] < 38 < x[c]
    for scale in (Fraction(1, 10), Fraction(10)):
        t = {n: (r if r <= 38 else 38 + scale * (r - 38)) for n, r in x.items()}
        for n, ps in prev.items():
            assert all(t[p] < t[n] for p in ps)
        assert t[b] - t[a] == x[b] - x[a]
        assert t[d] - t[c] == scale * (x[d] - x[c])


def main():
    data = json.load(gzip.open(PARENT / "books.json.gz", "rt"))
    count = 0
    for key, trial in data["trials"].items():
        if key.endswith("/1"):
            continue
        prev, coast, pilots = graphs(data, key, trial)
        common_clock_control(prev, coast)
        for ratio in (Fraction(1, 10), Fraction(1), Fraction(10)):
            times, clock = fixed_duration_clock(prev, coast, pilots, ratio)
            if key == "2/late/8/late/4/0/0":
                print(
                    "Outgoing/incoming",
                    ratio,
                    "durations",
                    *times,
                    "references",
                    *clock,
                )
                assert all(t > p for t, p in zip(times, clock))
        count += 1
    assert count == 104
    print(
        "104 complete graphs, 312 exact clock assignments, identical books and triggers."
    )


if __name__ == "__main__":
    assert __debug__
    main()
