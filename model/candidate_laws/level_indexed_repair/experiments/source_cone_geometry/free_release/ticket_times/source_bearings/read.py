"""Decode both work-chord bearings from signed work assays and the two actually visited doors."""

from fractions import Fraction as F
from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELL = HERE.parents[1] / "ow26_closure/retained_source/shell_balance"
RANGE = (
    SHELL / "wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range"
)
DETECT = SHELL / "marker_flights/bearings/detector"
M = run_path(str(RANGE / "read.py"))
D = run_path(str(DETECT / "read.py"))
load = M["load"]


def directions(tape):
    return {k: tuple(x % 8 for x in bytes.fromhex(v)) for k, v in tape.items() if v}


def responses(data, view, earlier, funds, dose, *, payers=None):
    sites = [*(data["sources"] + [30] if payers is None else payers), 2]
    roster = data["roster"]
    local = view["local"]
    observed = set(roster)
    assert set(local) == observed

    def subtract(books):
        paid = M["counts"](books, roster, sites, local)
        natural = M["counts"](view["blank"], roster, sites, local)
        diff = {h: paid[str(h)] - natural[str(h)] for h in sites}
        assert min(diff.values()) >= 0
        return diff

    cols = {2: subtract(view["centre"][str(dose)])}
    if funds:
        assert set(earlier["local"]) & observed == observed - {"7"}
        for k in observed - {"7"}:
            assert (
                earlier["local"][k] == local[k]
                and earlier["blank"][k] == view["blank"][k]
            )
        for h in sites[:-1]:
            prior = earlier["columns"][str(dose)][str(h)]
            columns = {k: prior[k] for k in observed - {"7"}}
            columns["7"] = view["missing7"][str(dose)][str(h)]
            cols[h] = subtract(columns)
    return cols


def matrix(cols, dose):
    return {
        (i, j): F(cols[i][i] + cols[j][j] - cols[i][j] - cols[j][i], 3 * dose)
        for i in cols
        for j in cols
    }


def bearing(squared, previous, where, centre):
    x, y, z = (
        squared[where, previous],
        squared[where, centre],
        squared[previous, centre],
    )
    assert x > 0 and y > 0
    dot2 = x + y - z
    det4 = 4 * x * y - dot2**2
    sin2 = det4 / (4 * x * y)
    return (x, y, z), det4, sin2, dot2


def measures():
    new = load(HERE / "books.json.gz")
    prior = load(RANGE / "books.json.gz")
    detected = load(DETECT / "books.json.gz")
    histories = load(RANGE.parent / "carrier/books.json.gz")
    b, c = homes = new["sources"]
    assert homes == prior["sources"] == detected["homes"] == histories["sources"]
    assert 2 not in prior["members"] and set(new["rows"]) == {
        "B3/0",
        "B3/115",
        "B3/23",
        "C3/0",
        "blank/0",
    }
    for key, test in new["rows"].items():
        arm, guide = key.split("/")
        first = prior["rows"][f"{key}/20"][0]["survey"]
        obs = detected["rows"][arm]
        detector = obs["trials"]["None" if guide == "0" else guide]
        source = histories["rows"][arm]["modes"]["route"]
        if guide != "0":
            source = source["guides"][guide]
        carrier = source["arms"]["20"]
        price = tuple(
            M["CARRIER"]["price"](
                h, carrier["cuts"][0]["prices"][str(h)], histories["roster"]
            )
            for h in homes
        )
        assert (
            price
            == D["prices"](detector["before"], homes, detected["roster"])
            == {"B3": (1, 2), "C3": (2, 1), "blank": (2, 2)}[arm]
        )
        verified = detector["probes"]["20"]
        final_price = D["prices"](verified["after"], homes, detected["roster"])
        assert directions(verified["signal"]["words"]) == directions(carrier["words"])
        route = D["flight"](20, verified["signal"], detected["roster"], [])
        source_marks = sorted(
            (i, u, v, mark) for i, (u, v, mark) in enumerate(route, 1) if v in homes
        )
        assert set(map(int, test["cuts"])) == {0, *[k for k, _, _, _ in source_marks]}
        if arm == "B3":
            start, finish = (5, 41) if guide == "23" else (7, 43)
            assert source_marks == [(start, 30, b, 16), (finish, 2, c, 18)]
            assert route[start][:2] == (b, 2) and route[finish - 1][:2] == (2, c)
            assert all(b not in (u, v) for u, v, _ in route[start + 1 : finish])
            assert final_price == (1, 1)
            cut0 = test["cuts"]["0"]["local"]
            assert (cut0[str(b)][1], cut0["2"][1], cut0[str(c)][1]) == (2, 1, 0)
            assert not any(v == 2 for _, v, _ in route[:start])
            for target, previous in [(b, 30), (c, 2)]:
                pilot = obs["pilots"][str(previous)]
                local, _, marks = D["ordered"](pilot["words"], detected["roster"])
                ticket = next(e for e in local[target] if e[1] == target)
                assert ticket == (previous, target, 1) and marks[ticket] == 16
                door = next(
                    v % 8
                    for v in bytes.fromhex(pilot["words"][str(target)])
                    if v % 8 >= 3
                )
                assert [
                    v % 8
                    for v in bytes.fromhex(verified["signal"]["words"][str(target)])
                    if v % 8 >= 3
                ] == [door]
        else:
            assert not source_marks
        origin = test["cuts"]["0"]
        for dose in (24, 96):
            cols = responses(new, origin, first, True, dose)
            for step, at in test["cuts"].items():
                rank = int(step)
                if rank == 0:
                    continue
                assert responses(new, at, None, False, dose)[2] == cols[2]
                for station in (2, 30, b, c):
                    v = str(station)
                    assert at["local"][v][1] == origin["local"][v][1] + sum(
                        to == station for _, to, _ in route[:rank]
                    )
                    assert at["local"][v][2] == origin["local"][v][2] + sum(
                        fr == station for fr, _, _ in route[:rank]
                    )
            distances = matrix(cols, dose)
            assert all(
                distances[i, j] == distances[j, i] > 0 for i, j in combinations(cols, 2)
            )
            yield key, dose, homes, distances, source_marks, price


def main():
    for key, dose, (b, c), sq, visits, prices in measures():
        values = [bearing(sq, 30, b, 2), bearing(sq, 2, c, b)]
        if visits:
            expect = {
                ("B3/0", 24): (F(8591, 9216), F(61, 96)),
                ("B3/0", 96): (F(8543, 9168), F(481, 764)),
                ("B3/115", 24): (F(8399, 9024), F(1067, 1715)),
                ("B3/115", 96): (F(8447, 9072), F(16803, 26885)),
                ("B3/23", 24): (F(8399, 9024), F(2087, 3312)),
                ("B3/23", 96): (F(8447, 9072), F(16803, 26885)),
            }
            assert tuple(result[2] for result in values) == expect[key, dose]
            assert all(result[3] > 0 for result in values)
        print(
            key,
            dose,
            "bid",
            prices,
            "visits",
            [(k, str(u)[-6:], str(v)[-6:]) for k, u, v, _ in visits],
        )
        for triangle, (d, det4, sin2, dot2) in zip(
            ("30-B-2", "2-C-B"), values, strict=True
        ):
            print(
                f"  {triangle}: 3N*d²={tuple(int(v * 3 * dose) for v in d)}, 4det={det4}, sin²={sin2}, "
                f"2dot={dot2}, cos={float(dot2) / (2 * sqrt(float(d[0] * d[1]))):+.8f}, "
                f"angle={degrees(acos(float(dot2) / (2 * sqrt(float(d[0] * d[1]))))):.5f}°"
            )
            assert det4 > 0 and 0 < sin2 <= 1
        if key.startswith("B3/"):
            assert bearing(sq, 2, c, 2)[2:] == (0, 2 * sq[c, 2])
            assert bearing(sq, b, 2, b)[2:] == (0, 2 * sq[2, b])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
