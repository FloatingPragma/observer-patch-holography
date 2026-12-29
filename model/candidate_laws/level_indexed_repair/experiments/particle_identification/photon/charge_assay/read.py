"""Recover compact conserved charge responses on a paid optical flight, using the standard library."""

from collections import deque
from functools import cache
from math import gcd
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
CHART = runpy.run_path(str(PI / "levels.py"))
door, drains = CHART["door"], CHART["drains"]
LEVEL = 202
OPTICS = runpy.run_path(str(HERE.parent / "angular_aperture/read.py"))
INTEGER = runpy.run_path(str(HERE / "conservation.py"))
CHARGE = runpy.run_path(str(PI / "charge/read.py"))


def load(path):
    with gzip.open(path, "rt") as handle:
        return json.load(handle)


@cache
def neighbours(u):
    result = []
    for side in range(3):
        v, back = door(LEVEL, u, side)
        assert door(LEVEL, v, back) == (u, side)
        result.append(v)
    assert len(set(result)) == 3
    return tuple(result)


def working(u):
    return not drains(LEVEL, u)


def flights():
    data = load(HERE.parent / "angular_aperture/books.json.gz")
    rosters = data["rosters"]
    assert all(tuple(row) == neighbours(int(u)) for u, row in rosters.items())
    flying = set()
    hits = misses = dark = 0
    for key, book in data["books"].items():
        sent, got = OPTICS["decode"](book, rosters)
        assert sent.pop(data["clock"]) == [160]
        if key.startswith("dark/"):
            assert not sent and got[160] == [data["clock"]]
            dark += 1
            continue
        sector, _, _ = key.split("/")
        path = [1940]
        queues = {u: deque(seq) for u, seq in sent.items()}
        while queues.get(path[-1]):
            path.append(queues[path[-1]].popleft())
        assert all(not q for q in queues.values())
        assert path[1] == 2035
        assert set(path).intersection(data["shutters"]) == {
            data["shutters"][int(sector)]
        }
        if path[-1] == 160:
            assert path[-2] == 417 and got[160] == [417, data["clock"]]
            hits += 1
        else:
            assert path[-1] == data["shutters"][int(sector)] and got[160] == [
                data["clock"]
            ]
            misses += 1
        flying.update(path)
    return flying, (hits, misses, dark)


def peel(variables, ternary=False):
    """A working equation with one unknown neighbour forces it to zero."""
    adjacent = {v for u in variables for v in neighbours(u)}
    rows = variables | {v for v in adjacent if working(v)}
    holes = sum(not working(v) for v in adjacent)
    remain = set(variables)
    pending = deque(sorted(rows))
    while pending:
        u = pending.popleft()
        # If 3q always vanishes, the central weight need not be known.
        if not ternary and u in remain:
            continue
        unknown = [v for v in neighbours(u) if v in remain]
        if len(unknown) == 1:
            v = unknown[0]
            remain.remove(v)
            pending.append(v)
            pending.extend(w for w in neighbours(v) if working(w))
    return remain, len(rows - variables), holes


def ternary_kernel(variables):
    """Solve all remaining harmonic equations and report independent compact calibrations."""
    if not variables:
        return []
    adjacent = {v for u in variables for v in neighbours(u) if working(v)}
    pivots = {}
    for u in sorted(adjacent):
        row = {v: 1 for v in neighbours(u) if v in variables}
        while row:
            k = min(row)
            a = row[k]
            if k not in pivots:
                pivots[k] = {v: (a * b) % 3 for v, b in row.items()}
                break
            for v, b in pivots[k].items():
                value = (row.get(v, 0) - a * b) % 3
                if value:
                    row[v] = value
                else:
                    row.pop(v, None)
    kernel = []
    for free in sorted(variables - pivots.keys()):
        mode = {free: 1}
        for k, row in sorted(pivots.items(), reverse=True):
            val = -sum(b * mode.get(v, 0) for v, b in row.items() if v != k) % 3
            if val:
                mode[k] = val
        assert all(
            sum(mode.get(v, 0) for v in neighbours(u)) % 3 == 0 for u in adjacent
        )
        kernel.append(mode)
    return kernel


def check_jobs():
    data = load(HERE / "jobs.json.gz")
    old = load(HERE.parent / "angular_aperture/books.json.gz")
    gates = data["shutters"]
    assert gates == old["shutters"]
    roster = data["roster"]
    assert all(tuple(row) == neighbours(int(u)) for u, row in roster.items())
    assert len(data["trials"]) == 72
    reports = 0
    for j in range(6):
        for turn in (1, -1):
            for mounting in ("closed", "open"):
                key = f"{j}/{turn}/{mounting}"
                prices, payees = {}, {}
                for source in ("dark", "flight", "direct"):
                    shot = data["trials"][key + "/" + source]
                    if source == "flight":
                        original = old["books"][key].copy()
                        # Remove only the independent closing payment, after settlement.
                        clock = str(old["clock"])
                        close_ticket = original.pop(clock)
                        assert len(close_ticket) == 2
                        terminal = original["160"][:-2]
                        if terminal:
                            original["160"] = terminal
                        else:
                            del original["160"]
                        assert original == shot["science"]
                    else:
                        assert not shot["science"]
                    prices[source], payees[source] = {}, {}
                    assert set(shot["jobs"]) == set(map(str, [*gates, 160]))
                    for name, attempts in shot["jobs"].items():
                        u = int(name)
                        assert all(a == [False, {}] for a in attempts[:-1])
                        ok, ticket = attempts[-1]
                        sent, got = OPTICS["decode"](ticket, roster)
                        assert ok and set(sent) == {u} and len(sent[u]) == 1
                        (v,) = sent[u]
                        assert got == {v: [u]}
                        prices[source][u] = len(attempts) - 1
                        payees[source][u] = v
                        reports += 1
                target = gates[j] if mounting == "closed" else 160
                assert prices["flight"] == prices["direct"]
                saved = {u: prices["dark"][u] - c for u, c in prices["flight"].items()}
                assert prices["dark"] == {
                    **{u: 1 + int(mounting == "closed") for u in gates},
                    160: 2,
                }
                assert all(value == int(u == target) for u, value in saved.items())
                assert payees["dark"] == payees["direct"]
                changed = {u for u in saved if payees["flight"][u] != payees["dark"][u]}
                assert changed == ({gates[j]} if mounting == "open" else set())
                signed = sum((-1) ** k * saved[u] for k, u in enumerate(gates))
                assert signed == ((-1) ** j if mounting == "closed" else 0)
    assert reports == 504
    print(
        "504 priced bilateral tasks; signed shutter savings +1/-1 closed, 0 open; open receiver saves 1."
    )


def main():
    flown, counts = flights()
    ball = flown | {u ^ 1 for u in flown}
    assert all(working(u) for u in ball)
    frontier = ball.copy()
    print("funded hit/miss, dark, distinct flown registers:", *counts, len(flown))
    expected = {
        0: (108, 56, 0, 0),
        8: (668, 90, 2, 0),
        16: (1584, 140, 8, 0),
        32: (4582, 234, 16, 0),
        48: (8946, 312, 32, 2012),
    }
    assert counts == (30, 42, 6) and len(flown) == 54
    for radius in range(49):
        if radius in expected:
            residual, rim, holes = peel(ball)
            ternary, _, _ = peel(ball, True)
            modes = ternary_kernel(ternary)
            assert not modes
            assert (len(ball), rim, holes, len(residual)) == expected[radius]
            if residual:
                unknowns, equations = INTEGER["reduce_units"](
                    residual, neighbours, working
                )
                assert len(unknowns) == 2 and INTEGER["determinant_gcd"](equations) == 1
            print(
                f"radius {radius}: {len(ball)} coefficients, {rim} exterior equations, "
                f"{holes} adjacent collector registers; zero in every abelian group."
            )
        if radius < 48:
            frontier = {v for u in frontier for v in neighbours(u) if working(v)} - ball
            ball.update(frontier)

    data = load(PI / "charge/books.json.gz")
    positive, offsets = CHARGE["calibrate"](data)
    for rev in (0, 1):
        for late in (0, 1):

            def case(arm):
                return data["cases"][f"{rev}/{late}/{arm}"]["probe"]

            zero = CHARGE["read_meter"](case("blank"), offsets)
            assert [
                (CHARGE["read_meter"](case(s), offsets) - zero) % 3
                for s in ("neutral", "plus", "minus")
            ] == [0, 1, 2]
    for lane in (0, 1):
        sites = {u ^ lane: w for u, w in positive.items()}
        variables, eqs = INTEGER["reduce_units"](
            peel(set(sites))[0], neighbours, working
        )
        assert len(variables) == 1 and gcd(*(row[0] for row in eqs)) == 3
        modes = ternary_kernel(peel(set(sites), True)[0])
        assert len(modes) == 1
        orientation = modes[0][next(iter(sites))] * next(iter(sites.values())) % 3
        assert {u: w * orientation % 3 for u, w in modes[0].items()} == sites
    check_jobs()
    print(
        "Independent 36-register standard permits exactly 3-torsion; paid readings 0, +1, -1."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
