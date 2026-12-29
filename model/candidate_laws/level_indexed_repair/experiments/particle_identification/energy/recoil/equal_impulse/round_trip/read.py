"""Recover the independent funding histories and audit the one-clock velocity bound."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from graphlib import TopologicalSorter
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(filename):
    with gzip.open(HERE / filename, "rt") as stream:
        return json.load(stream)


def histories(row, mode, clock):
    """All assignments of excess units consistent with credits, issues and admissions."""
    near = {int(u): v for u, v in row["near"].items()}
    order = {int(u): v for u, v in row["priority"].items()}
    a = row["path"][0]
    receipts, issues, predecessors, operations = {}, {}, {}, {}
    contacts = defaultdict(list)
    for u0, page in row["pages"].items():
        u = int(u0)
        ordinal = Counter()
        for i, w in enumerate(bytes.fromhex(page), 1):
            assert 0 <= w < 6
            kind = "out" if w < 3 else "in"
            v = near[u][w] if kind == "out" else order[u][w - 3]
            ordinal[kind, v] += 1
            edge = (u, v) if kind == "out" else (v, u)
            key = (*edge, ordinal[kind, v])
            book = issues if kind == "out" else receipts
            book[key] = u, i
            predecessors[u, i] = [(u, i - 1)] if i > 1 else []
            operations[u, i] = kind, key
            contacts[u].append((kind, v))
    assert issues.keys() == receipts.keys()
    for ticket, intake in receipts.items():
        predecessors[intake].append(issues[ticket])

    starts = {}
    funding = defaultdict(list)
    outer = clock in ("outer", "long")
    if outer:
        starts["outer"] = a
        assert contacts[a][0] == ("out", row["outer"][1])
    names = ["target"] if mode != "driver only" else []
    if mode in ("hit", "driver only"):
        names.append("driver")
    if mode == "local":
        names.append("guide")
    if clock == "inner":
        names.append("inner")
    donors = row["donors"]
    assert len(set(donors)) == len(donors)
    if outer:
        assert [u for u, _ in row["granted"]] == donors
        for tag, (u, after) in zip(names, row["granted"], strict=True):
            assert after == int(u == a)
            funding[u, after + 1].append((tag, u))
            if u != a:
                predecessors[u, after + 1].append((a, 1))
    else:
        starts.update(zip(names, donors, strict=True))
    states = [(starts, {tag: [u] for tag, u in starts.items()})]
    for event in TopologicalSorter(predecessors).static_order():
        u, _ = event
        kind, ticket = operations[event]
        next_states = []
        for places, routes in states:
            for tag, home in funding[event]:
                places[tag] = home
                routes[tag] = [home]
            source, dest = (u, ticket) if kind == "out" else (ticket, u)
            candidates = [k for k, loc in places.items() if loc == source]
            assert candidates
            for tag in candidates:
                route = routes.copy()
                if kind == "in":
                    route[tag] = [*routes[tag], u]
                next_states.append((places | {tag: dest}, route))
        states = next_states
    return contacts, [route for _, route in states]


def verify_flights():
    data = load("books.json.gz")
    assert set(data) == {
        f"{lane}/{n}/{m}/{c}/{o}"
        for lane in (0, 1)
        for n in (2, 3)
        for m in ("hit", "local", "preset", "solo", "driver only")
        for c in ("off", "inner", "outer", "long")
        for o in (0, 1)
    }
    close = defaultdict(set)
    count = 0
    ambiguous = set()
    for key, row in data.items():
        lane, n, mode, clock, order = key.split("/")
        n = int(n)
        path, inner, outer = row["path"], row["inner"], row["outer"]
        a, b, driver, trap = path[0], path[-1], row["driver"], row["trap"]
        book, routes = histories(row, mode, clock)
        if len(routes) > 1:
            ambiguous.add(key)
            assert (
                lane == "1" and n == 2 and mode == "hit" and clock in ("inner", "off")
            )
            returned = path + path[-2::-1]
            assert {
                (tuple(r["target"][: len(returned)]), r["driver"][-1]) for r in routes
            } == {(tuple(returned), trap), (tuple([*path, trap]), a)}
            continue
        for r in routes:
            if "driver" in r:
                assert r["driver"] == [driver, b, trap]
            if mode == "local":
                assert r["guide"] == [b, trap]
            if "outer" in r:
                assert r["outer"] == outer
            if mode == "driver only":
                assert "target" not in r
                if clock == "inner":
                    assert r["inner"] == [*inner[:3], *path[1:], *path[-2::-1]]
                    assert book[a][0] == ("in", inner[1])
                continue
            if mode == "solo":
                assert r["target"] == [*path, trap]
                continue
            returned = path + path[-2::-1]
            assert r["target"][: len(returned)] == returned
            if clock == "inner":
                assert r["inner"][: len(inner)] == inner
        if mode not in ("hit", "local", "preset"):
            continue
        count += 1
        ours = ("in", path[1])
        assert book[a].count(("out", path[1])) == book[a].count(ours) == 1
        if clock in ("outer", "long"):
            assert book[a][:2] == [("out", outer[1]), ("out", path[1])]
            pair = book[a].index(ours) < book[a].index(("in", outer[-2]))
            close[n, clock].add(pair)
            if clock == "long" or n == 2:
                assert pair
        if clock == "inner":
            assert book[a][:3] == [
                ("out", path[1]),
                ("in", inner[1]),
                ("out", inner[3]),
            ]
            pair = book[a].index(("in", inner[3])) < book[a].index(ours)
            close[n, clock].add(pair)
            if n == 3:
                assert pair
    assert len(ambiguous) == 4 and count == 92
    assert close[2, "inner"] == close[3, "outer"] == {False, True}
    print(
        f"{count} reversals in {len(data)} complete or locally stopped flights. "
        "Four ambiguous short collisions fail the identity test."
    )


def verify_rulers():
    rows = load("ruler.json.gz")
    responses = run_path(str(HERE.parent / "incoming/common_ruler/read.py"))[
        "responses"
    ]
    assert set(rows) == {
        f"{lane}/{n}/{m}/long/0/{s}"
        for lane in (0, 1)
        for n in (2, 3)
        for m in ("hit", "local")
        for s in ("open", "return")
    }
    for key, row in rows.items():
        _, n, _, _, _, _ = key.split("/")
        a, _, b, _ = row["ends"]
        finite, green = responses(row)

        def chord_squared(matrix):
            return matrix[a, a] + matrix[b, b] - matrix[a, b] - matrix[b, a]

        exact = chord_squared(green)
        assert exact == {"2": Fraction(39, 55), "3": Fraction(7, 9)}[n]
        assert abs(chord_squared(finite) - exact) < Fraction(1, 900)
    for n, d in ((2, Fraction(39, 55)), (3, Fraction(7, 9))):
        print(
            f"{n} contacts: squared chord {d}; lower bound per enclosing "
            f"clock round trip {4 * sqrt(d):.6f}."
        )


def verify_guide():
    flights = load("books.json.gz")
    panels = load("guide.json.gz")
    assert len(panels) == 36
    for key, row in panels.items():
        shot, stage = key.rsplit("/", 1)
        base = flights[shot]
        mode = shot.split("/")[2]
        fork = base["path"][-1]
        prefix = row["prefix"]
        assert base["pages"][str(fork)].startswith(prefix)
        assert (
            len(prefix) // 2
            == {
                "initial": 0,
                "ready": {"preset": 0, "local": 1, "hit": 2}[mode],
                "passed": {"preset": 2, "local": 3, "hit": 4}[mode],
            }[stage]
        )
        before, after = row["readings"]
        if stage == "initial" and mode == "local":
            assert before == after
        else:
            assert all(not text for text in before.values())
        (w,) = bytes.fromhex(after[str(fork)])
        dest = base["near"][str(fork)][w]
        expected = {
            "initial": base["trap"] if mode != "preset" else base["path"][-2],
            "ready": base["path"][-2],
            "passed": base["driver"],
        }[stage]
        assert expected == dest
        assert {int(u) for u, text in after.items() if text} == {fork, dest}
        (receive,) = bytes.fromhex(after[str(dest)])
        assert 3 <= receive < 6 and row["priority"][str(dest)][receive - 3] == fork
        if stage == "passed":
            assert row["clocks"][str(dest)] == 0
    print(
        "The struck guide redirects the independent bid to the driver-side witness "
        "on that witness’s first receipt in every post-return panel."
    )


if __name__ == "__main__":
    assert __debug__
    verify_flights()
    verify_rulers()
    verify_guide()
