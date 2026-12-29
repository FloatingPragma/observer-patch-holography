"""Test the closed signed bond current against every local density and a separate buyer."""

from collections import Counter


def verify(data, old, prior, charge, tickets, quote):
    chart = data["chart"]
    roots = prior["roots"]()
    dec = prior["book"]

    def local(u, b):
        price, side = quote(u, b)
        n = 2 - price
        return n, (
            n * charge[u] + sum(charge[u] - charge[v] for v in chart[u][0][:side])
        ) % 3

    panels = []
    for arm in data["ensemble"]:
        init, final = Counter(), Counter()
        states = {k: [Counter(), Counter()] for k in ("before", "pending", "after")}
        current = Counter()
        sinks = Counter()
        work = Counter()
        clocks = Counter()
        responses = {k: [0] * 4 for k in ("opening_query", "closing_query")}
        for r in arm:
            opening = r["opening"]
            z = old["runs"]["science-first"][6 * opening]
            hist, _ = dec(old["books"][z], old["chart"], 16)
            ending, flight = prior["strand"](hist, roots[opening], 0)
            sinks[flight[-1]] += 1
            assert r["admit_tick"] == 15 - len(flight)
            for name, segment in (("pending_words", flight[:-1]), ("closing", flight)):
                words = r[name]
                sent = tickets(words)
                assert Counter(
                    {(u, v): n for (u, v), n in sent.items() if u != 12}
                ) == Counter(zip(segment, segment[1:]))
                expected = [[] for _ in chart]
                for u, v in zip(segment, segment[1:]):
                    expected[u].append(chart[u][0].index(v))
                    expected[v].append(3 + chart[v][1].index(u))
                for u in range(12):
                    actual = bytes.fromhex(dict(words).get(u, ""))
                    assert [
                        x for x in actual if x < 3 or chart[u][1][x - 3] != 12
                    ] == expected[u]
                clock = [chart[6][1][k - 3] for k in bytes.fromhex(dict(words)[6])]
                if name == "pending_words":
                    assert clock == [12] * 13
                else:
                    assert (
                        clock == [12] * 13 + ([0] if flight[-1] == 6 else []) + [12] * 3
                    )
                    clocks[tuple(clock)] += 1
            for u, v in zip(flight, flight[1:]):
                if v == 6 + u:
                    continue
                if v == (u + 1) % 6:
                    current[u] += charge[v]
                    work[u] += 1
                else:
                    assert v == (u - 1) % 6
                    current[v] -= charge[v]
                    work[v] -= 1
            for key in states:
                count, inventory = states[key]
                for u, bid in enumerate(r[key]):
                    n, z = local(u, bid)
                    count[u] += n
                    inventory[u] += z
                    expstock = 1 + int(key == "pending" and u == flight[-2])
                    assert n == expstock
            init[quote(2, r["before"][2])[1]] += 1
            final[quote(2, r["after"][2])[1]] += 1
            for frame in ("opening_query", "closing_query"):
                target = responses[frame]
                costs = []
                for n, (asked, (bids, jobs)) in enumerate(r[frame]):
                    order = roots[opening] if frame == "opening_query" else ending
                    neighbours = [1, 3, 8]
                    destinations = [neighbours[(order[2] + i) % 3] for i in range(n)]
                    assert tickets(asked) == Counter((2, v) for v in destinations)
                    paid = tickets(jobs)
                    assert (
                        set(paid) == {(8, v) for v in chart[8][0]} and paid.total() == 3
                    )
                    base = 1 + int(frame == "closing_query" and flight[-1] == 8)
                    funds = 4 - base - destinations.count(8)
                    assert bids == [0] * (3 - funds) + [8] * funds
                    costs.append(funds)
                for n, cost in enumerate(costs):
                    target[n] += costs[0] - cost
        panels.append((sinks, clocks, states, init, final, current, responses, work))
    a, b = panels
    assert a[0] == b[0] == {6: 2, 7: 1, 8: 1} and a[1] == b[1]
    assert a[3] == b[3] and a[4] != b[4]
    for key in a[2]:
        n, x = a[2][key]
        m, y = b[2][key]
        assert n == m and all((x[i] - y[i]) % 3 == 0 for i in range(6))
    difference = [a[5][j] - b[5][j] for j in range(6)]
    assert difference == [1] * 6
    assert (
        [a[7][i] for i in range(6)] == [b[7][i] for i in range(6)] == [2, 1, 0, 0, 0, 0]
    )
    assert [a[5][i] for i in range(6)] == [-2, 1, 1, 0, 0, 2]
    assert [b[5][i] for i in range(6)] == [-3, 0, 0, -1, -1, 1]
    assert a[6]["opening_query"] == b[6]["opening_query"]
    assert [x - y for x, y in zip(a[6]["closing_query"], b[6]["closing_query"])] == [
        0,
        1,
        1,
        0,
    ]
    # All counts differing by full turns at neutral site 0 give the same k
    # through its three doors. The entering and leaving oriented signed
    # bond differences would be opposite, regardless of other sites.
    assert charge[0] == 0 and all(charge[v] == -1 for v in chart[0][0])
    assert [k for k in range(3) if k == (-k) % 3] == [0]
    return difference, a[6], b[6]
