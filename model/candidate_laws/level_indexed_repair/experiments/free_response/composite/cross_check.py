"""Verify the six-way experiment without the acquisition engine."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
design = runpy.run_path(str(HERE / "cross.py"))
audit = runpy.run_path(str(HERE / "echo_check.py"))
study, contacts, stock = audit["study"], design["contacts"], design["stock"]


def routes(names, paths, edges):
    """The two exact paths converge after 15 payments apiece."""
    d, p, q, k, v, c, x, b, gate, h = (names[i] for i in (
        32676953, 32676930, 32676940, 32674341, 32674355, 32674358, 32674364,
        32674360, 32674339, 32674342))
    a, = set(contacts(p)) - set(names.values())
    first = paths[0][::-1] + (a, p, k, x, v, c, v, q, d)
    for path in paths[1:]:
        second = path[::-1] + (gate, b, gate, h, k, p, d)
        assert len(first) == len(second) == 16
        paid = Counter()
        times = Counter()
        for i in range(15):
            assert first[i] != second[i]
            for u, w in ((first[i], first[i+1]), (second[i], second[i+1])):
                doors = contacts(u)
                assert doors[(doors.index(edges[u]) + times[u]) % 3] == w
                times[u] += 1
                paid[u, w] += 1
        yield [first[0], second[0]], paid


def deposit(paid, source, names):
    p, q, x, v = (names[i] for i in (32676930, 32676940, 32674364, 32674355))
    a, = set(contacts(p)) - set(names.values())
    s = stock.get(source, 0)
    value = Counter({source: s})
    for (i, j), n in paid.items():
        value[i] -= n * stock.get(j, 0)
        value[j] += n * stock.get(j, 0)
    common = {p: 1, q: 2, x: 1, v: 1, a: 1}
    assert sum(common.values()) % 3 == 0
    assert study["sparse"](value) == (common | {source: s} if s else common)


def verify():
    data = study["book"](design["ARCHIVE"])
    assert len(data["rosters"]) == 2
    checks = Counter()
    for priority, roster in enumerate(data["rosters"]):
        for i, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(i))
            assert payers == sorted(filter(study["working"], doors), reverse=bool(priority))
        for key, names, edges, paths in design["mounts"]():
            d, t, u, b, r = (names[i] for i in (32676953, 32676958, 32674367, 32674360, 32676943))
            assert not {u, b}.intersection(stock)
            cases = data["data"].pop(f"{key}/{priority}")
            assert len(cases) == 6 and len(paths) == 4
            close = study["ball"](d, 5)
            near = study["ball"](d, 2)
            pairs = list(product(*[sorted(i for i in near if i % 2 == lane) for lane in (0, 1)]))
            for expected, prep in enumerate((u, b), 1):
                group = cases[:3] if prep == u else cases[3:]
                for (donors, path), outcomes in zip(routes(names, paths, edges), group, strict=True):
                    assert set(outcomes) == {"none", "local", "after"}
                    if prep == u:
                        path[u, b] += 1
                    for mode, record in outcomes.items():
                        plan = [([prep], None), (donors, (d, 4) if mode == "local" else None)]
                        if mode != "none":
                            plan.append(([d, d], None))
                        logs = audit["check_visits"](record, roster, (t, d), edges, {b}, plan)
                        assert min(logs[d][:2]) >= 3 and max(logs[d][2:4]) < 3
                        paid = study["past"](logs, roster, d, 2)
                        assert paid == path
                        deposit(paid, donors[1], names)
                        if mode != "none":
                            assert record[1:3] == [[2, 3, 4], [0, 0, 1, expected, 2]]
                            assert logs[r][2] >= 3 and (logs[r][3] >= 3) == (expected == 2)
                            assert sum(study["past"](logs, roster, d, 4).values()) == (
                                58 if expected == 1 else 77)
                        checks[mode] += 1
                for mode in ("none", "local", "after"):
                    books = [outcomes[mode][0] for outcomes in group]
                    for i in close:
                        assert len({log.get(str(i)) for log in books}) == 1
                    for pair in pairs:
                        reports = [audit["reader"]["trace"](log, roster, pair)[1] for log in books]
                        assert reports[0] == reports[1] == reports[2]
                    positive, negative = books[1:]
                    changed = {int(i) for i in positive.keys() | negative.keys()
                               if positive.get(i) != negative.get(i)}
                    assert changed == {paths[2][-2], paths[2][-1], paths[3][-1]}
    assert not data["data"]
    return dict(checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
