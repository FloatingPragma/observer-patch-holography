"""Independently trace the paid probe routes between Z, W and the source writer."""

import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRACE = run_path(str(HERE.parents[1] / "survey" / "read.py"))["trace"]


def follow(grantee, phase, prior, sites, roster):
    # Exactly one exterior grant drives the entire extension on a cleared copy.
    ray = TRACE(grantee, phase["words"], roster)
    assert len(ray) > 1
    after = [c + ray[1:].count(h) for c, h in zip(prior, sites, strict=True)]
    assert phase["clocks"] == after
    return ray, after


def examine(row, sites, roster, mode):
    z, w, writer = sites
    cut = row["start"]
    assert cut[:2] == [9, 1]
    previous = cut
    if mode == "early":
        _, previous = follow(writer, row["pilot"], previous, sites, roster)
    assert previous == row["before"] and previous[0] == 9
    routes = []
    books = []
    z_counts = []
    through_w = []
    clocks = []
    for launch, phase in enumerate(row["launches"], 1):
        ray, after = follow(z, phase, previous, sites, roster)
        z_date, w_date = previous[:2]
        w_visits = []
        departure = 0
        for hop, site in enumerate(ray[1:], 1):
            if site == w:
                w_date += 1
                w_visits.append(w_date)
            if site == z:
                z_date += 1
                if w_visits:
                    through_w.append(
                        (launch, z_date, tuple(w_visits), ray[departure : hop + 1])
                    )
                departure = hop
                w_visits = []
        routes.append(ray)
        z_counts.append(z_date - previous[0])
        clocks.append(tuple(after[:2]))
        books.append(phase["words"])
        previous = after
    if mode == "late":
        follow(writer, row["pilot"], previous, sites, roster)
    assert len(routes) == 16
    return routes, books, clocks, z_counts, through_w


def main():
    out = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    shared_excursions = []
    for width, case in out.items():
        (z,) = (int(h) for h in case["roster"] if h.endswith("364096"))
        sites = (z, case["w"], 25)
        reference = {}
        settings = {
            "".join(a) + "/" + "".join(b)
            for a in product("01", repeat=2)
            for b in product("01", repeat=2)
        }
        assert set(case["rows"]) == settings
        for specimen, programs in sorted(case["rows"].items()):
            assert set(programs) == {"late", "early"}
            s, x = specimen.split("/")
            for mode, record in programs.items():
                assert record["start"][2] == {"3": 20, "5": 23}[width] + int(
                    s[0]
                ) + int(x[0])
                answer = examine(record, sites, case["roster"], mode)
                if specimen == "00/00":
                    reference[mode] = answer
                else:
                    assert answer == reference[mode]
        late_routes, _, _, late_returns, late_w = reference["late"]
        early_routes, _, _, early_returns, early_w = reference["early"]
        changed = sum(a != b for a, b in zip(late_routes, early_routes, strict=True))
        assert sum(v > 0 for v in late_returns) == 10 and sum(late_returns) == 20
        assert (changed, sum(v > 0 for v in early_returns), sum(early_returns)) == {
            "3": (11, 10, 20),
            "5": (9, 8, 21),
        }[width]
        assert (late_returns[0], early_returns[0]) == {"3": (0, 3), "5": (3, 3)}[width]
        launch, z_date, w_dates, flight = late_w[-1]
        assert (launch, z_date, w_dates, flight.index(sites[1]), len(flight) - 1) == (
            16,
            29,
            (9,),
            15,
            24,
        )
        assert any(ray[:3] == (z, ray[1], z) for ray in late_routes)
        shared_excursions.append(flight)
        assert early_w[-1][2:] == late_w[-1][2:]
        assert early_w[-1][:2] == {"3": (16, 29), "5": (15, 30)}[width]
        print(
            f"Collar {width}, 16 settings: returns {sum(late_returns)} → {sum(early_returns)}, "
            f"{changed}/16 routes respond to the earlier pilot. W[9] lies on both marked returns."
        )
    assert shared_excursions[0] == shared_excursions[1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
