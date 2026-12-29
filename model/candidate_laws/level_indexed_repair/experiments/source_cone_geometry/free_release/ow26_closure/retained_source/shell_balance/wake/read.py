"""Compare the paid notebooks with independent forecasts from the blank calibration."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OUTER = run_path(str(HERE.parent / "crossing.py"))
FLIGHT = run_path(str(HERE.parent / "marker_flights/read.py"))["flight"]


def predict(bench, loaded, used, origin):
    edges, home = [], origin
    while home in loaded:
        count = used.get(home, 0)
        dest = bench[home][1][count % 3]
        used[home] = count + 1
        edges.append((home, dest))
        home = dest
    loaded.add(home)
    return edges


def inputs():
    forecast = OUTER["load"]("forecast.json.gz")
    bench = {
        int(k): OUTER["station"](forecast, int(k)) for k in forecast["calibration"]
    }
    survey = OUTER["load"]("books.json.gz")
    depth = {h: i for i, homes in enumerate(survey["layers"]) for h in homes}
    assert len(bench) == 319
    return bench, depth


def quote(q, home, roster):
    cost, send, receive = q[str(home)]
    assert cost in (1, 2) and send % 8 < 3 and 3 <= receive % 8 < 6
    peer = roster[str(home)]["doors"][send % 8]
    assert roster[str(peer)]["incoming"][receive % 8 - 3] == home
    assert send >> 3 == receive >> 3
    return cost


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    bench, depth = inputs()
    a, b, c = data["homes"]
    left, right, third = data["witnesses"]
    assert a == 7 and b == 25 and left == 124 and not data["collectors"]
    terminals = ((b, left, 118), (c, right, 124), (c, left, 118), (b, third, 124))
    for i, donor in enumerate(data["donors"]):
        row = data["rows"][str(donor)]
        loaded = {h for h, station in bench.items() if station[0]} | {a}
        used = {}

        def path(key, source):
            return FLIGHT(source, row[key], data["roster"], data["collectors"])

        clocks = {k: list(v) for k, v in row["clocks"]["base"].items()}
        for stage, origin, terminal, cut in zip(
            ("first", "second", "third"),
            (donor, donor, 115),
            terminals[i],
            ("formed", "news", "probed"),
            strict=True,
        ):
            edges = path(stage, origin)
            directions = [(u, v) for u, v, _ in edges]
            assert (
                directions == predict(bench, loaded, used, origin)
                and edges[-1][1] == terminal
            )
            for u, v, _ in edges:
                if str(u) in clocks:
                    clocks[str(u)][1] += 1
                if str(v) in clocks:
                    clocks[str(v)][0] += 1
            assert clocks == row["clocks"][cut]
            sites = {x for pair in directions for x in pair}
            if stage == "first":
                assert all(depth[x] < 6 for x in sites)
            elif stage == "second":
                assert sites.isdisjoint({b, c})
                assert {x for x in sites if depth[x] == 6} == {terminal}
                assert path("marked", donor) == [(u, v, 16) for u, v in directions]
            else:
                assert len(edges) == 1 and all(depth[x] >= 5 for x in sites)
        for cut, prices in row["prices"].items():
            source = tuple(quote(prices, h, data["roster"]) for h in (a, b, c))
            expected = (1, 1, 2) if terminals[i][0] == b else (1, 2, 1)
            assert source == ((1, 1, 1) if cut == "topped" else expected)
            outside = tuple(
                quote(prices, h, data["roster"]) for h in (left, right, third)
            )
            if cut == "formed":
                assert outside == (2, 2, 2)
            elif cut == "news":
                assert outside == tuple(
                    1 if h == terminals[i][1] else 2 for h in (left, right, third)
                )
        assert (
            row["fill"] == {"words": {}, "loss": 0}
            and row["full_probe"] == row["third"]
        )
        assert path("local_news", 115) == [(115, 124, 0)]
        assert path("local_probe", 115) == [(115, 118, 0)]
        print(
            f"Donor …{str(donor)[-6:]}: deposit at …{str(terminals[i][0])[-6:]}, "
            f"news to …{str(terminals[i][1])[-6:]}, independent landing {terminals[i][2]}."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
