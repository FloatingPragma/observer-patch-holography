"""Infer grants from two grant-priced endpoints and the intervening source book."""

import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parent / "read.py"))
decode = reader["decode"]
SITES = (1679, 1689, 1285, 1666)


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def price(window, site, pilot, doors):
    logs, _, _ = decode(window, doors, 653)
    book = logs[site]
    assert book[0][:2] == book[-1][:2] == (True, pilot)
    assert book[0][3] == 1 and book[-1][3] == 2
    assert all(not item[0] and item[3] == 1 for item in book[1:-1])
    assert sum(not item[0] for item in logs[pilot]) == 6
    assert all(not t[0] or t[1] == site for t in logs[pilot])
    return len(book) - 2


def check():
    data = load(HERE / "books.json.gz")
    doors = {int(u): r for u, r in data["doors"].items()}
    science = load(HERE.parent / "books.json.gz")["cases"]
    local = load(HERE.parent / "substitute/books.json.gz")["cases"]
    calibration = [
        price(data["calibration"][str(s)], 1666, doors[1666][0], doors)
        for s in range(4)
    ]
    assert calibration == [0, 1, 2, 2]
    report = {}
    assert data["cases"].keys() == {
        "together",
        "B-intake",
        "B-cleared",
        "near",
        "mixer",
        "primed",
    }
    for name, series in data["cases"].items():
        is_remote = name in ("together", "B-intake", "B-cleared")
        case = (
            science[f"held/2/distinct/{name}"] if is_remote else local[f"{name}/live"]
        )
        grant_counts, totals, lower = [], [], []
        for u in SITES:
            readout = series[str(u)]
            tape = case["science"].get(str(u), "")
            primer = case.get("primer", {}).get(str(u), "")
            assert tape.startswith(primer) and readout["science"] == tape[len(primer) :]
            pilot = readout["pilot"]
            assert pilot == doors[u][0] and u in doors[pilot]
            for endpoint in ("start", "end"):
                assert [price(w, u, pilot, doors) for w in readout[endpoint]] == [1, 2]
            # Both endpoints resolved at one resident. The primer is outside this interval.
            signed = [1 if w % 8 < 3 else -1 for w in bytes.fromhex(readout["science"])]
            d = signed.count(1)
            r = signed.count(-1)
            totals.append([d, r])
            net = 0
            previous_peak = 0
            for delta in signed:
                net += delta
                previous_peak = max(previous_peak, net)
            lower.append(previous_peak)
            grant_counts.append(d - r)
        assert grant_counts == lower
        assert grant_counts == ([1, 1, 0, 0] if is_remote else [0, 0, 1, 1])
        assert totals == (
            [[7, 6], [9, 8], [7, 7], [7, 7]]
            if is_remote
            else [[1, 1], [7, 7], [8, 7], [8, 7]]
        )
        report[name] = grant_counts
    return report


if __name__ == "__main__":
    print("Grants measured at 1679, 1689, 1285 and 1666:", check())
