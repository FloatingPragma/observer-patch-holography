"""Distinguish the two prepared routes using C's clock and test the later exits."""

from bisect import bisect_left
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
OPT = LAB["OPT"]
FLIGHT = LAB["PARENT"]["M"]["flight"]
LOAD = LAB["load"]


def whole(row, home):
    return bytes.fromhex(row["prior"][str(home)] + row["words"][str(home)])


def clock_read(row, group, ring, chart):
    c, r = ring[:2]
    e = group["emitter"]
    de, dc = group["clocks"]
    events, tickets, _ = OPT["books"](row["prior"], row["words"], chart)
    motor_issues = {u for u in tickets if u[0] in (de, dc)}
    paths = Counter((u[0], tickets[u][0]) for u in motor_issues)
    marks = {}
    for home, driver in ((c, dc), (e, de)):
        assert all(paths[driver, dest] == 14 for dest in chart[str(driver)]["doors"])
        marks[home] = sorted(
            v for u, v in tickets.items() if (u[0], v[0]) == (driver, home)
        )
    route = OPT["ordinary"](e, tickets, motor_issues)
    assert set(tickets) == motor_issues | {u for u, _ in route}
    assert all(events[u] // 8 & 8 for u, _ in route)
    assert all(v[0] == u[0] and v[1] < u[1] for (_, v), (u, _) in zip(route, route[1:]))
    assert [e, *(v[0] for _, v in route)] == [e, *ring, e]
    outward, caught = route[0]
    departed, returned = route[1][0], route[-2][1]
    issued, heard = route[-1]
    assert (caught[0], departed[0], returned[0], issued[0]) == (c,) * 4
    assert route[1][1][0] == r == route[-2][0][0]
    stamps = tuple(
        bisect_left(marks[h], (h, v))
        for h, v in (outward, caught, departed, returned, issued, heard)
    )
    return marks, caught, departed, returned, stamps


def verify_prices(row, chart, c, r):
    b = 25
    for stage, payee in (("opening_bids", r), ("closing_bids", None)):
        b_offers, c_offers = row[stage]
        assert b_offers[:2] == [{}, {}] and len(b_offers) == 3
        assert FLIGHT(b, b_offers[-1], chart) == [b, 30]
        assert c_offers[:1] == [{}] and len(c_offers) == 2
        path = FLIGHT(c, c_offers[-1], chart)
        assert len(path) == 2 and path[0] == c
        if payee is not None:
            assert path[1] == payee
        else:
            assert (
                path[1]
                == chart[str(c)]["doors"][(chart[str(c)]["doors"].index(r) + 2) % 3]
            )


def check(box, controls, prior):
    chart, ring = box["roster"], box["ring"]
    c, r = ring[:2]
    assert ring == controls["ring"]
    LAB["check"](controls, True, prior)
    pinned = {}
    e = controls["trials"]["ring"]["emitter"]
    for mode, group in box["trials"].items():
        assert group["emitter"] == e
        path = ring if mode == "ring" else [c, r, c]
        historical = prior["trials"][mode]["sources"]["1"]["exposures"]["source mark"][
            "beams"
        ]
        expected = {
            int(h): LAB["PARENT"]["RAY"]["path"](int(h), beam["words"], prior["roster"])
            for h, beam in historical.items()
        }
        assert len(expected) == 3
        for key, row in group["books"].items():
            first, hold = key.split("/")
            launch = int(first)
            delay = {"replace0": 1, "replace3": 3, "replace4": 4}[hold]
            uninterrupted = controls["trials"][mode]["books"][first + "/occupied"]
            assert row["opening_bids"] == uninterrupted["opening_bids"]
            assert row["closing_bids"] == uninterrupted["closing_bids"]
            verify_prices(row, chart, c, r)
            if hold == "replace0":
                assert all(row[key] == uninterrupted[key] for key in uninterrupted)
            assert row["probes"] == uninterrupted["probes"]
            marks, caught, depart, back, stamps = clock_read(row, group, path, chart)
            d = 4 if mode == "ring" else 1
            assert stamps == (
                launch,
                launch,
                launch + delay,
                launch + delay + d,
                launch + delay + d,
                launch + delay + d,
            )
            handling = row["handling"]
            assert set(handling) == {"caught", "replaced"}
            catch_ver, catch_bin = handling["caught"]
            replace_ver, replace_bin = handling["replaced"]
            assert [catch_ver, catch_bin] == [caught[1], launch]
            assert (c, replace_ver) == marks[c][replace_bin - 1]
            assert (
                replace_bin == launch + delay
                and caught < (c, replace_ver) < depart < back
            )
            assert sum(depart < t < back for t in marks[c]) == d
            exits = {}
            for h, forecast in expected.items():
                full = FLIGHT(h, row["probes"][str(h)], chart)
                assert full[: len(forecast)] == forecast
                approach, fork, exit_site = full[len(forecast) - 3 : len(forecast)]
                assert (exit_site == approach) == (mode == "ring")
                exits[h] = (approach, fork, exit_site)
            pinned[launch, mode, hold] = row, exits
    for launch in (2, 6):
        row, exits = pinned[launch, "ring", "replace0"]
        copy, other = pinned[launch, "bypass", "replace4"]
        assert whole(row, e) == whole(copy, e) and len(whole(row, e)) == 18
        assert len(bytes.fromhex(row["words"][str(e)])) == 16
        assert (
            row["opening_bids"] == copy["opening_bids"]
            and row["closing_bids"] == copy["closing_bids"]
        )
        one, two = whole(row, c), whole(copy, c)
        assert (
            len(one) == len(two) == 21
            and one[: launch + 5] == two[: launch + 5]
            and one[launch + 5] != two[launch + 5]
        )
        assert whole(row, e) != whole(pinned[launch, "bypass", "replace3"][0], e)
        assert {h: (p, y) for h, (p, y, _) in exits.items()} == {
            h: (p, y) for h, (p, y, _) in other.items()
        }
        assert len({y for _, y, _ in exits.values()}) == 2
        assert all(z != other[h][2] for h, (_, _, z) in exits.items())
        print(
            "launch",
            launch,
            "equal E entries",
            len(whole(row, e)),
            "first different C entry",
            launch + 6,
            "later exits (issuer, fork, ring, bypass; suffixes)",
            [
                (h % 1000000, y % 1000000, z % 1000000, other[h][2] % 1000000)
                for h, (_, y, z) in exits.items()
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    held, ordinary, old = (
        LOAD(HERE / s) for s in ("held.json.gz", "remote.json.gz", "../books.json.gz")
    )
    for archive in (held, ordinary):
        assert (
            set(archive) == {"14", "18"}
            and archive["14"]["trials"] == archive["18"]["trials"]
        )
    for width, box in held.items():
        check(box, ordinary[width], old[width])
