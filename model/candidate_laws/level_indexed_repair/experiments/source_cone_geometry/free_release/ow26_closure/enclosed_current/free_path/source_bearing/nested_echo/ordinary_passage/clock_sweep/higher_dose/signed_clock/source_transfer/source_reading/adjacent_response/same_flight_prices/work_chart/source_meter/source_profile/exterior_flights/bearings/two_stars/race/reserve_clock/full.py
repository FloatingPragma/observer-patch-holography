"""Repeatable issue slots across the same two returns, with full stock throughout the comparison."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).resolve().with_name("read.py")))
R = D["R"]
DIGEST = "87cd82954bdc883a3306ee0d6c01a1df8413d6764f2a8d9208d1393a20e8d50b"


def check_stock(row, n, gate):
    cuts = {
        "before": {69: n},
        "on": {70: n},
        "after": {71: n},
        "split": {70: 12, 74: n - 12},
    }[gate]
    c, d, s = 34, 35, 1
    floor = 10**6
    tape = bytes.fromhex(row["books"]["52"])
    for j, (i, h, start, grant, c2, d2, end) in enumerate(row["batches"]):
        assert (i, h, start) == (c, d, s)
        assert grant == cuts.pop(c + d, 0)
        s += grant
        if j % 2:
            assert c2 == c and d2 - d == min(3, s - 1)
            if d < 42 and d2 >= 37:
                assert d2 - d == 3
        else:
            assert d2 == d and 0 <= c2 - c <= 3
        # Match every paid operation and track the floor, including
        # intermediate holdings within a batch, from the same cut.
        for op in tape[c + d - 68 : c2 + d2 - 68]:
            if op >= 3:
                s += 1
                c += 1
            else:
                assert s > 1
                d += 1
                s -= 1
            if 37 <= d <= 42:
                floor = min(floor, s)
        assert (c, d, s) == (c2, d2, end)
    assert not cuts and c >= 38 and d >= 42
    return floor


def extend(raw, edge, dates):
    # Every unspecified local step and flight costs at least one in this
    # example. Take the earliest compatible dates in topological order.
    graph = TopologicalSorter()
    for site, page in raw.items():
        u = int(site)
        for k in range(len(bytes.fromhex(page))):
            v = u, k
            graph.add(v)
            if k:
                graph.add(v, (u, k - 1))
            if v in edge:
                graph.add(v, edge[v])
    past = {}
    floor = min(dates.values()) - 1 - sum(len(page) for page in raw.values())
    for v in graph.static_order():
        u, k = v
        lower = floor
        if k:
            lower = max(lower, past[u, k - 1] + 1)
        if v in edge:
            lower = max(lower, past[edge[v]] + 1)
        past[v] = dates.get(v, lower)
        assert past[v] >= lower, (v, past[v], lower)
    assert dates.items() <= past.items()
    return len(edge)


def price(raw, edge, late, a=2, b=2, T=12, X=8, Y=18):
    # Date the first three funded batches and identify every flight of the
    # common arms by the matched ledger, independently of its local prices.
    tape = bytes.fromhex(raw["52"])
    paid = [i for i, x in enumerate(tape) if x < 3][1:]
    dates = {(52, 1): -1}
    for i, k in enumerate(paid[: 9 + int(late)]):
        j = i - int(late)
        t = 0 if j < 0 else T * (j // 3 + int(late)) + (0, a, a + b)[j % 3]
        dates[52, k] = t
    assert dates[52, paid[0]] == 0
    V = dates[52, paid[1]]
    assert V == (T if late else a)
    assert dates[52, paid[6]] - V == (T + a + b if late else 2 * T - a)
    assert a + b < X < T and T + a + b < Y < 2 * T - a
    first, near, far = [i for i, op in enumerate(tape) if op >= 3][:3]
    assert first == 1
    dates.update(
        {
            (52, near): X,
            (52, far): V + Y,
            (33, 0): 1,
            (33, 1): X - 1,
            (79, 0): V + 1,
            (79, 1): V + 7,
            (110, 0): V + 8,
            (110, 1): V + 14,
            (79, 2): V + T + 1,
            (79, 3): V + 15,
            (79, 4): V + Y - 1,
        }
    )
    for end in ((33, 0), (52, near), (79, 0), (79, 2), (110, 0), (79, 3), (52, far)):
        assert dates[end] - dates[edge[end]] == 1
    return extend(raw, edge, dates)


def check():
    data = D["archive"]("full.json.gz", DIGEST)
    assert set(data) == {R["A"], R["B"], R["CONTROL"]}
    assert data[R["A"]] == data[R["CONTROL"]]
    floors = []
    tickets = 0
    for lab, prefix, roster, sink, _, _ in R["load"]():
        D["ordinal"](prefix, roster)
        opened, _, _ = D["follow"](prefix, roster, sink)
        assert set(data[lab]) == {
            f"{n}/{s}" for n in (15, 24, 36) for s in ("before", "on", "after", "split")
        }
        for key, row in data[lab].items():
            amount, gate = key.split("/")
            n = int(amount)
            late = gate == "after"
            if not late:
                other = data[lab][f"{n}/on"]
                assert (row["books"], row["marks"]) == (other["books"], other["marks"])
            floors.append(check_stock(row, n, gate))
            _, reports, edge = D["follow"](row["books"], roster, sink, opened)
            assert len(row["marks"]) == 8
            assert all(reports[k] == v for k, v in row["marks"].items())
            assert reports["79/110"][:3] == [11, 11, 12]
            assert reports["110/79"][0] == 20
            assert reports["79/52"][:3] == [35 + int(late), 36, 36]
            assert reports["33/52"][0] == 35
            assert reports["52/79"][:3] == [19, 19, 22]
            assert reports["35/52"][3] == 35 + int(late)
            for u, w in ((79, "31352"), (110, "32"), (33, "40")):
                assert bytes.fromhex(row["books"][str(u)]).startswith(
                    bytes(map(int, w))
                )
            tape = bytes.fromhex(row["books"]["52"])
            paid = [i for i, x in enumerate(tape) if x < 3][1:]
            replies = [i for i, x in enumerate(tape) if x >= 3]
            assert (replies[2] > paid[6]) == late
            assert (edge[33, 0], edge[79, 0], edge[79, 2]) == (
                (52, paid[0]),
                (52, paid[1]),
                (52, paid[4]),
            )
            assert edge[110, 0] == (79, 1) and edge[79, 3] == (110, 1)
            assert edge[52, replies[1]] == (33, 1) and edge[52, replies[2]] == (79, 4)
            tickets += price(row["books"], edge, late)
    assert len(floors) == 36 and min(floors) == 11
    print("36 funded releases. Minimum stock", min(floors), "through issues 37 to 42.")
    print(tickets, "directed payments dated, including each routed control.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
