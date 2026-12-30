"""Count every admissible release gap and replay the recorded meetings."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
acquire = runpy.run_path(str(HERE / "windows.py"))
reader = runpy.run_path(str(HERE / "relay_check.py"))
design, check = reader["design"], reader["check"]
cross, study = reader["cross"], reader["study"]
contacts, stock = reader["contacts"], reader["stock"]


def meets(d, ports, i, j, chart, turn):
    """Two remaining tasks on a full guide. No clocks, global times or price inputs."""
    turn = turn.copy()

    def move(site):
        direction = turn[site]
        turn[site] = (direction + 1) % 3
        return chart[site][direction]

    # The first task has just arrived. The new one may have to wait one visit.
    if (i - j) % 2:
        i = move(i)
    while i != d and j != d and i in chart and j in chart:
        left, right = move(i), move(j)
        if left == right == d:
            return {i, j} == ports
        i, j = left, right
    return False


def enumerate_meetings(names, edges, prep):
    """Count the survivors independently, up to D's first receipt or absorption."""
    d, p, q, b, u = (names[i] for i in (32676953, 32676930, 32676940, 32674360, 32674367))
    targets = sorted(set(edges) - {d})
    chart = {i: contacts(i) for i in edges}
    doors = {i: chart[i].index(first) for i, first in edges.items()}
    if prep == u:
        assert chart[u][doors[u]] == b
        doors[u] = (doors[u] + 1) % 3
    total, hits = 0, {}
    for x in targets:
        turn = doors.copy()
        local = Counter((u, b) if prep == u else ())
        payer, gap = x, 0
        while payer in chart and payer != d:
            next_site = chart[payer][turn[payer]]
            turn[payer] = (turn[payer] + 1) % 3
            local[payer] += 1
            local[next_site] += 1
            gap += 1
            if gap >= 2 and next_site != d and next_site in chart:
                total += len(targets)
                for y in targets:
                    if meets(d, {p, q}, next_site, y, chart, turn):
                        hits[x, gap, y] = (payer, local[payer])
            payer = next_site
    return total, hits


def verify():
    data = study["book"](acquire["ARCHIVE"])
    assert len(data["rosters"]) == 2
    checks = Counter()
    for key, names, old, paths in cross["mounts"]():
        d, p, q, b, u = (names[i] for i in (32676953, 32676930, 32676940, 32674360, 32674367))
        edges = design["stations"](old, paths)
        pair = design["readers"](names, paths)[0]
        expected = [enumerate_meetings(names, edges, prep) for prep in (u, b)]
        for pr, roster in enumerate(data["rosters"]):
            for i, (doors, payers) in roster.items():
                assert tuple(doors) == contacts(int(i))
                assert payers == sorted(filter(study["working"], doors), reverse=bool(pr))
            groups = data["data"].pop(f"{key}/{pr}")
            local = reader["short_detector"](d, paths)
            seven = study["ball"](d, 7)
            negative, junction = paths[3][-1], paths[3][-2]
            for prep, (total, rows), (n, meetings) in zip((u, b), groups, expected, strict=True):
                assert n == total and len(rows) == len(meetings)
                assert [tuple(row[:3]) for row in rows] == list(meetings)
                checks["trials"] += total
                witness = {}
                for a, gap, c, row in rows:
                    plan = [([prep], None), ([a], meetings[a, gap, c]), ([c], None)]
                    logs = check["check_visits"](row, roster, pair, edges, {b}, plan,
                                                 funding_record=False)
                    value = reader["decision"](logs[d], roster[str(d)][1], {p, q}, row[2])
                    assert value is not None
                    answer = reader["revised"](row[2][1], logs, roster, names, paths)
                    result = reader["accounts"]["balance"](logs, roster, d, stock)
                    short = local(logs, roster, row[2][1])
                    assert short == local(result[2], roster, row[2][1])
                    truth = (stock.get(a, 0) + stock.get(c, 0)) % 3
                    assert result[0] == short == truth
                    reader["accounts"]["verify"](result, u, b, prep, (a, c))
                    checks[answer, truth] += 1
                    if c == p and (a, gap) in ((negative, 15), (junction, 10)):
                        assert row[2][1] == 1
                        assert (logs[junction][0] >= 3) == (a == negative)
                        witness[truth] = (row[1:], {i: logs[i] for i in seven if i in logs},
                                          {i: result[2][i] for i in seven if i in result[2]})
                assert witness[1] == witness[2]
                checks["opposite"] += 1
    assert not data["data"]
    return dict(checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
