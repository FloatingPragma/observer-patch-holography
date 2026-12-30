"""Independent reconstruction from ticket order and clock-only controls."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "predict.py"))
FREE = run_path(str(HERE.parents[1] / "read.py"))
load = LAB["load"]
tickets = LAB["LAB"]["tickets"]


def clock(row, roster, sink):
    alone, active = row["alone"], row["timed"]
    assert tickets(alone, roster, sink)[1] == {1: 270}
    tickets(active, roster, sink)
    assert alone["2"] == "03"*90 and roster[2][1][:2] == [1, 9]
    flight = row["release"]
    for h in alone.keys() | flight.keys() | active.keys():
        ops = bytes.fromhex(active.get(h, ""))
        marks = bytearray()
        ordinary = bytearray()
        for op in ops:
            sender = int(h) if op < 3 else roster[int(h)][1][op-3]
            (marks if sender == 1 else ordinary).append(op)
        assert marks.hex() == alone.get(h, "")
        assert ordinary.hex() == flight.get(h, "")
    tape = bytes.fromhex(active["2"])
    assert tape[:12] == bytes([3])*11 + bytes([0])
    stop = tape.index(4)
    assert all(x == 3 for x in tape[12:stop])
    return stop - 12


def read(s, books, forecast):
    source, roster, sink, _, _ = LAB["setup"](LAB["KEY"], int(s), 96)
    assert source == books["source"]
    trials = books["trials"]
    assert trials.keys() == forecast["paths"].keys()
    assert {int(h) for h, row in trials.items() if "timed" in row} == set(forecast["timed"])
    routes = {}
    for h, row in trials.items():
        prep, _ = FREE["recorded_route"](int(h), row["purchase"], roster, sink)
        path, _ = FREE["recorded_route"](2, row["release"], roster, sink)
        assert [prep, path] == forecast["paths"][h]
        routes[int(h)] = prep, path
        if "timed" in row:
            assert 2*clock(row, roster, sink) == path.index(2, 1)
    return routes


def compare(routes, trials):
    eligible, pairs = LAB["classify"](routes)
    assert len(eligible) == 135 and len(pairs) == 17
    indiscernible = 0
    for h, k, length in pairs:
        left, right = (trials[str(u)] for u in (h, k))
        for row in (left, right):
            assert not row["purchase"].get("2")
            assert row["release"]["2"] == "000401"
            assert row["release"]["11"] == "0301"
        assert left["timed"]["2"] == right["timed"]["2"]
        a, b = [routes[u][1][:length+1] for u in (h, k)]
        assert a != b and a[-1] == b[-1] == 2
        differences = set()
        for u in set(a) & set(b):
            if LAB["visits"](a, u) == LAB["visits"](b, u):
                continue
            differences.add(u)
            # Excluding the two possible buyers, agreement on the earlier
            # word always implies agreement up to the return in this panel.
            if u not in (h, k):
                assert left["purchase"].get(str(u)) != right["purchase"].get(str(u))
        assert differences
        indiscernible += 1
    assert indiscernible == 17
    print("Different routes at identical launcher counts", Counter(n for _, _, n in pairs))


def check():
    raw = load(HERE / "books.json.gz")
    forecasts = json.loads((HERE / "forecast.json").read_bytes())
    assert LAB["predict"]() == forecasts
    assert raw.keys() == forecasts.keys()
    for s, books in raw.items():
        trials = books["trials"]
        routes = read(s, books, forecasts[s])
        if s == "3":
            compare(routes, trials)
        else:
            eligible, _ = LAB["classify"](routes)
            assert len(eligible) == 139
            assert trials["0"]["timed"]["2"] == trials["24"]["timed"]["2"]
            for h in eligible:
                release = trials[str(h)]["release"]
                assert release["2"] == "000401"
                assert release["11"].startswith("0301" if h == 24 else "0300")
            print("Earlier payment at 24 changes the next issue at 11 in one of 139")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
