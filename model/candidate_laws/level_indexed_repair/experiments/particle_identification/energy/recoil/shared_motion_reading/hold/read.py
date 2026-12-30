"""Only compact books, public charts, grants and task receipts enter this comparison."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
WORK = run_path(str(HERE.parent / "read.py"))
ROUND = WORK["ROUND"]
FLIGHT = WORK["FLIGHT"]
load = WORK["load"]


def classify(launch, inward, pilot):
    """Return one of three answers, without timing the services."""
    assert launch[:2] == [("out", pilot), ("out", inward)]
    assert len(launch) == 6 and launch[2][0] == "in"
    if launch[3][0] == "in":
        return "joint"
    assert launch[3][0] == "out" and launch[4][0] == "in"
    return "return" if launch[2][1] == inward else "pilot"


def local_case(path, driver, trap, fork_book):
    """Read the payer order and the expenditure between the first two receipts."""
    before = path[-2]
    assert [u for k, u in fork_book if k == "out"] == [trap, before]
    assert sorted(u for k, u in fork_book if k == "in") == sorted([before, driver])
    assert fork_book[0][0] == "in" and fork_book[-1][0] == "out"
    if fork_book[1][0] == "in":
        return "together"
    return "early" if fork_book[0][1] == driver else "late"


def read(old, row, clock):
    charts = row["charts"]
    pages = row["pages"]
    path, driver, trap = old["path"], old["driver"], old["trap"]
    start, fork, x = path[0], path[-1], old["inner"][3]
    assert len(bytes.fromhex(row["digest"])) == 32
    # Match the entire continuation. The archived shot stopped at pilot return.
    shot = dict(old, pages=pages, near={u: c[0] for u, c in charts.items()},
                priority={u: c[1] for u, c in charts.items()})
    events, choices = FLIGHT["histories"](shot, "hit", clock)
    assert WORK["bilateral"](pages, charts) == {
        u: [(kind == "out", v) for kind, v in items] for u, items in events.items()
    }
    mark = classify(events[start], path[1], old["outer"][1])
    case = local_case(path, driver, trap, events[fork])
    for u in (x, trap):
        assert len(events[u]) == 1 and events[u][0][0] == "in"
        prior, paid = row["tests"][str(u)]
        assert prior[1] == paid[1]
        assert [WORK["assay"](r, u, charts) for r in (prior, paid)] == [4, 3]
    assert [WORK["assay"](r, x, charts) for r in row["controls"]] == [3, 2, 1]
    assert all(r[1] == row["controls"][0][1] for r in row["controls"])

    # Check every route in both directions. The fork always pays the trap
    # first. The launcher's first exit after the returns always pays X.
    possible = set()
    for assignment in choices:
        assert assignment["outer"][:len(old["outer"])] == old["outer"]
        assert assignment["target"][:len(path)] == path
        assert assignment["driver"][:2] == [driver, fork]
        who, = [name for name in ("target", "driver") if assignment[name][-1] != trap]
        suffix = assignment[who][assignment[who].index(fork)+1:]
        assert suffix[:len(path)-1] == path[-2::-1]
        caught, = [name for name, route in assignment.items() if route[-1] == x]
        possible.add((who, caught))
    returning = {"early": ["target"], "late": ["driver"], "together": ["target", "driver"]}[case]
    expected = {(who, name) for who in returning
                for name in {"return": [who], "joint": [who, "outer"], "pilot": ["outer"]}[mark]}
    assert possible == expected and len(choices) == len(expected)
    return case, mark, possible


def changed(left, right):
    assert set(left) == set(right)
    return {int(u) for u, book in left.items() if book != right[u]}


def check():
    originals = load(ROUND / "books.json.gz")
    prices = load(HERE.parent / "books.json.gz")
    long, short = [load(HERE / f) for f in ("books.json.gz", "pilot.json.gz")]
    counts = Counter()
    for lane, length, order in product(range(2), (2, 3), range(2)):
        by_clock = {}
        for clock, trials in (("long", long), ("outer", short)):
            key = f"{lane}/{length}/hit/{clock}/{order}"
            old, rows = originals[key], trials[key]
            start, fork = old["path"][0], old["path"][-1]
            first = rows["early"]
            assert set(rows) == {"early", "together", "late"}
            assert all(first["pages"][u].startswith(b) for u, b in old["pages"].items())
            if not lane and clock == "long":
                assert first["controls"] == prices[key]["controls"]
                assert first["tests"][str(old["inner"][3])] == [
                    prices[key]["rows"][-1][cut] for cut in ("old", "new")
                ]
            for name, row in rows.items():
                case, mark, routes = read(old, row, clock)
                assert name == case
                forecast = "return"
                if clock == "outer":
                    forecast = ("return", "joint", "pilot")[length-2+int(case == "late")]
                assert mark == forecast
                assert all(row[field] == first[field] for field in ("tests", "controls", "charts"))
                diff = set() if case == "early" else {fork}
                if clock == "outer" and case == "late":
                    diff.add(start)
                assert changed(first["pages"], row["pages"]) == diff
                counts[clock, length, name, mark, len(routes)] += 1
            by_clock[clock] = rows
        for name, row in by_clock["long"].items():
            for u in [*old["path"][1:], old["driver"], old["trap"], old["inner"][3]]:
                assert row["pages"][str(u)] == by_clock["outer"][name]["pages"][str(u)]
    assert len(long) == len(short) == 8
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    for result, number in sorted(check().items()):
        print(result, number)
