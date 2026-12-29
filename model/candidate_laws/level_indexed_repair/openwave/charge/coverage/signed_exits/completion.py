"""Choose a completion from measured tasks alone and audit its new tickets."""

from pathlib import Path

HERE = Path(__file__).resolve().parent


def plan(roster, start, ready, stock):
    workers = sorted(roster)
    turns = {u: (start[u] - ready[u]) % 3 for u in workers}
    need = {u: 1 - stock[u] + turns[u] for u in workers}
    for u in workers:
        for i in range(turns[u]):
            v = roster[u][0][(ready[u] + i) % 3]
            if v != 40:
                need[v] -= 1
    while min(need.values()) < 0:
        u = min(need, key=need.get)
        need[u] += 3
        turns[u] += 3
        for v in roster[u][0]:
            if v != 40:
                need[v] -= 1
    return {u: n for u, n in need.items() if n}, turns


def check(reader, chart, records, work, h, offset, gain):
    roster, start, _ = chart
    archive = reader["load"](HERE / "completed.json.gz")
    join = reader["join"]
    one = dict.fromkeys(start, 1)
    totals = []

    def finish(raw, ready, stock):
        grants, word = raw
        supplied = {int(u): n for u, n in grants.items()}
        required, turns = plan(roster, start, ready, stock)
        assert required == supplied
        books = reader["unpack"](word)
        after, final, exits, _, n = join(books, roster, ready, stock, supplied)
        assert final == one and after == start
        assert all(sum(x % 8 < 3 for x in books[u]) == turns[u] for u in turns)
        total = gain * reader["signed"](exits) - sum(
            h[u] * m for u, m in supplied.items()
        )
        assert total == sum(
            reader["inventory"](start, ready, stock, h, offset).values()
        )
        totals.append((sum(supplied.values()), n))
        return total

    for source, (flight, rows) in enumerate(
        zip(records["flights"], archive["flights"], strict=True)
    ):
        readings = [
            finish(row, *reader["price"](cut, roster)[:2])
            for row, cut in zip(rows, flight["cuts"], strict=True)
        ]
        assert readings == [h[source]] * (len(readings) - 1) + [h[source] - gain]
    values = {}
    for (u, v, _, paid, setup, _), row in zip(work, archive["turns"], strict=True):
        ready, stock, *_ = join(
            reader["unpack"](setup), roster, start, one, {u if paid else v: 1}
        )
        values[u, paid] = finish(row, ready, stock)
        assert values[u, paid] == h[u if paid else v]
    assert [values[u, True] - values[u, False] for u in (0, 3, 1, 10, 12, 17)] == [
        0,
        0,
        0,
        0,
        2,
        2,
    ]
    return len(totals), max(m for m, _ in totals), sum(n for _, n in totals)
