"""Read bilateral tickets, work prices, a donor account and the three-way control."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "light/read.py"))
T = run_path(str(HERE.parent / "light/triples.py"))
S, Y, D = L["S"], L["Y"], L["DELIVERY"]
chart, incoming, Q = L["chart"], L["incoming"], L["Q"]
panel = L["P"]["panel"]


def clear(opening, grants):
    """Reconstruct all local records. Only the 30 priced sites may issue."""
    stock = Counter({u: n for u, (n, _) in opening.items()})
    hands = {u: k for u, (_, k) in opening.items()}
    stock.update(grants)
    lane = 0
    edges, first, later = [], defaultdict(bytearray), defaultdict(bytearray)
    # Include the initial lane-0 visit even when the grants all land on lane 1.
    for step in range(100):
        if max(stock.values()) <= 1:
            break
        entries = later if step else first
        payers = defaultdict(list)
        for u in sorted(stock):
            if u % 2 != lane or stock[u] <= 1:
                continue
            for _ in range(min(3, stock[u] - 1)):
                k = hands[u]
                v = chart(u)[k]
                assert v % 2 != lane and u in incoming(v)
                entries[str(u)].append(k)
                payers[v].append(u)
                edges.append((u, v))
                hands[u] = (k + 1) % 3
                stock[u] -= 1
        for v, sources in payers.items():
            slots = sorted(incoming(v).index(u) for u in sources)
            entries[str(v)].extend(3 + k for k in slots)
            stock[v] += len(slots)
        lane = 1 - lane
    else:
        raise AssertionError("Payment limit exceeded")
    result = {u: (stock[u], hands.get(u)) for u in stock}
    return (
        result,
        edges,
        [{u: w.hex() for u, w in part.items()} for part in (first, later)],
    )


def joined(parts):
    a, b = parts
    return {k: a.get(k, "") + b.get(k, "") for k in a.keys() | b.keys()}


def inventory(cold, held):
    # Unpriced exterior contacts receive at most once, never issue and
    # were vacant in the preparation. Their door offsets cancel.
    core = {u: held[u] for u in cold}
    vector = L["changes"](cold, core)
    for u in held.keys() - cold.keys():
        assert held[u] == (1, None)
        L["add"](vector, u, Q.get(u, 0))
    return sum(vector.values()) % 3


def assay(roster, cold, held, edges, data):
    prices, shot = data
    fresh = panel(prices, roster, Counter(edges), Counter(v for _, v in edges))
    assert fresh == {u: held[u] for u in cold}
    _, _, parts = clear(held, [D])
    assert joined(parts) == shot
    return L["route"](shot, D)


def grants_at(u, before, after, edges):
    # This observable uses two paid prices and the intervening local book.
    return after[u][0] - before[u][0] + sum(int(a == u) - int(b == u) for a, b in edges)


def main():
    records = L["load"](HERE / "books.json.gz")
    roster = records["roster"]
    for u, (doors, payers) in roster.items():
        assert tuple(doors) == chart(int(u))
        assert tuple(payers) == incoming(int(u))
    keys = T["main"]()
    same = Counter()
    for key, (opening, trials) in zip(keys, records["rows"], strict=True):
        cold = panel(opening[0], roster, Counter(), Counter())
        assert cold == {
            **{u: (1, h) for u, h in key},
            Y: (0, chart(Y).index(L["IN"])),
            D: (1, chart(D).index(Y)),
        }
        assert L["route"](opening[1], D) == [D, Y]
        assert set(trials) == set(map(str, S))
        for s, sign, detector in zip(S, (1, 2, 0), L["OUTS"], strict=True):
            assert s % 2 == 0 and Q.get(s, 0) == sign
            neighbours = chart(s)
            assert len(set(neighbours)) == 3
            assert all(v in cold and v not in Q for v in neighbours)
            serial, controls = trials[str(s)]
            assert len(serial) == 3
            held, edges = cold, []
            for n, (entries, data) in enumerate(serial, 1):
                held, extra, segments = clear(held, [s])
                assert joined(segments) == entries
                edges.extend(extra)
                path = assay(roster, cold, held, edges, data)
                assert inventory(cold, held) == n * sign % 3
                assert grants_at(s, cold, held, edges) == n
                if n == 1:
                    launch = L["route"](entries, s)
                    assert len(launch) == 16 and launch[-2:] == [L["IN"], Y]
                    assert set(path) & set(L["OUTS"]) == {detector}
                    original = path
                if path == original:
                    same[s, n] += 1
                else:
                    assert (s, n, path[-1]) == (33358336, 3, 33358340)
                    assert not set(path) & set(L["OUTS"])
            # Compare the two simultaneous programs with the three serial grants.
            rest = []
            for expected, (program, snapshot) in zip(
                ([s] * 3, list(neighbours)), controls, strict=True
            ):
                grants, first, suffix = program
                assert grants == expected
                end, events, segments = clear(cold, grants)
                assert segments == [first, suffix]
                if s in grants:
                    assert set(first) == set(map(str, (s, *neighbours)))
                    assert set(bytes.fromhex(first[str(s)])) == {0, 1, 2}
                else:
                    assert first == {}
                assert grants_at(s, cold, end, events) == grants.count(s)
                assert end == held and inventory(cold, end) == 0
                assert assay(roster, cold, end, events, snapshot) == path
                rest.append(suffix)
            assert rest[0] == rest[1]
    assert all(same[s, n] == 18 for s in S for n in (1, 2))
    assert [same[s, 3] for s in S] == [18, 10, 18]
    print("All 54 second probes repeat the first route. Third repeats +18, −10, 0:18.")
    print("54 triples and direct controls agree after lane 0. Donors count 3 versus 0.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
