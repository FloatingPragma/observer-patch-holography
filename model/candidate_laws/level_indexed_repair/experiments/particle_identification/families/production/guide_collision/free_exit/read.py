"""Follow the unique budget from the source and check each buyer against its blank."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REF = run_path(str(HERE.parent / "read.py"))


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def flight(row, src, chart):
    books = {u: bytes.fromhex(t) for u, t in row["books"]}
    step = Counter()
    route = [src]
    while step[route[-1]] < len(books[route[-1]]):
        u = route[-1]
        k = books[u][step[u]]
        assert k < 3
        v = chart[str(u)][0][k]
        step[u] += 1
        j = books[v][step[v]]
        assert 3 <= j < 6 and chart[str(v)][1][j - 3] == u
        step[v] += 1
        route.append(v)
    assert dict(step) == {u: len(t) for u, t in books.items()}
    end = route[-1]
    assert end == row["receiver"]
    for name, price in (("purchase", 1), ("blank", 2)):
        attempts = row[name]
        assert attempts[:-1] == [[8, []]] * price
        status, writes = attempts[-1]
        assert status == 0 and len(writes) == 2
        words = dict(writes)
        door = words[end]
        assert 0 <= door < 3
        v = chart[str(end)][0][door]
        receipt = words[v]
        assert 3 <= receipt < 6 and chart[str(v)][1][receipt - 3] == end
    assert row["purchase"][-1] == row["blank"][-1]
    return route


def check(level):
    guide = load(REF["GUIDE"] / f"level{level}.json.gz")
    archive = load(HERE.parent / f"level{level}.json.gz")
    sample = load(HERE / "books.json.gz")[str(level)]
    case = archive["settings"]["4/4"]
    sites = guide["sites"]
    active = set(range(31)) | {guide["sides"][i][0] for i in (11, 19)}
    physical = {sites[i] for i in active}
    center = sites[15]
    chart = sample["chart"]
    assert sample["center"] == center and sample["sources"] == [sites[11], sites[19]]
    assert len(sample["cases"]) == 6
    results = {}
    for arm, src in enumerate((11, 19)):
        paths, _ = REF["decode"](
            case["controls"][("left", "right")[arm]],
            archive["records"],
            guide["chart"],
            ready_doors(guide, archive, case, active, arm),
            active,
            [src],
            0,
        )
        prefix = [sites[j] for j in paths[0]]
        assert prefix == sample["prefixes"][arm] and prefix[-1] == center
        neighbor_indices = ([14, 16], [16, 14])[arm]
        exits = [sites[k] for k in neighbor_indices] + [sites[guide["sides"][15][0]]]
        rows = []
        for direction, first in zip(("back", "across", "side"), exits, strict=True):
            door = chart[str(center)][0].index(first)
            row = sample["cases"][f"{arm}/{door}"]
            route = flight(row, sites[src], chart)
            assert route[: len(prefix) + 1] == prefix + [first]
            assert all(u in physical for u in route[:-1]) and route[-1] not in physical
            if direction == "across":
                assert route[len(prefix) + 1] == center and route.count(center) == 2
            rows.append(
                [
                    direction,
                    len(prefix) - 1,
                    len(route) - len(prefix),
                    route[-1],
                    route.count(center),
                ]
            )
        assert len({row[3] for row in rows}) == 2
        results[("left", "right")[arm]] = rows
    return results


def ready_doors(guide, archive, case, active, arm):
    # Recover the enrolled half opening by counting actual paid jobs on the
    # earlier sequence, ignoring all future sensor data.
    hands = guide["hands"].copy()
    for n in case["shots"][: case["pilots"][arm]]:
        REF["decode"](n, archive["records"], guide["chart"], hands, active, [11, 19], 0)
    return hands


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (3, 202):
        print(level, check(level))
