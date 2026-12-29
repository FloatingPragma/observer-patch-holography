"""Interrogate the catch clock. The decoder sees only its supplied route table and the answers."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = HERE.parent / "particle_identification/photon/charged_target/converted_pair"
D, X, B = 32676894, 32676889, 32676891
JUNCTION = 2037
BEFORE = (2035, 2038, 2042, 2047, 2044)
WITNESS = 32676988


def routes():
    read = runpy.run_path(str(LAB / "catch_origin_read.py"))
    original = read["load"](LAB / "catch_origin.json.gz")["rows"]
    decode = read["OPEN"]["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"]
    paths = {}
    for sense in (-1, 1):
        row = original[f"{sense}/flight"]
        path = decode(row["science"], 1940)
        assert path[-5:] == [B, 32676884, B, D, X]
        assert path[-8] == WITNESS and path[-5165] == JUNCTION
        assert path.count(B) == 2 and len(set(path)) == len(path)-1
        paths[sense] = path
    assert paths[-1][:-5165] == [1940, 2035, 2044, 2047, 2042]
    assert paths[1][:-5165] == [1940, 2035, 2038]
    assert paths[1][-5165:] == paths[-1][-5165:]
    return paths


def interrogate(common, report):
    """No launch, label, clock rate or sense enters here."""
    def farther(h):
        station = common[-h-1]
        answer = report(station)-int(station == B)
        assert answer in (0, 1)
        return bool(answer)

    if not farther(4099):
        low, high = 4, 4099
    elif not farther(5164):
        low, high = 4100, 5164
    else:
        bits = [report(station) for station in BEFORE]
        assert all(bit in (0, 1) for bit in bits)
        return 5165+sum(bits)
    while low < high:
        mid = (low+high)//2
        if farther(mid):
            low = mid+1
        else:
            high = mid
    return low


def menu(paths):
    """A finite implication from the verified single-surplus paths."""
    common = paths[1][-5165:]
    counts = Counter()
    for path in paths.values():
        paid = Counter()
        for n in range(1, len(path)):
            paid[path[-n]] += 1
            if n < 4:
                continue
            calls = []

            def read(station):
                calls.append(station)
                return paid[station]

            assert interrogate(common, read) == n
            assert len(calls) <= 13 and len(calls) == len(set(calls))
            counts[len(calls)] += 1
        # Removing the first ticket drops a receipt only at the odd station 2035.
        assert path[:2] == [1940, 2035]
        assert Counter(path[1:])-Counter(path[2:]) == {2035: 1}
    assert paths[1][2] == 2038 and paths[-1][4] == 2042
    assert paths[1][3:] == paths[-1][5:]
    return counts


def samples(paths):
    for sense, path in paths.items():
        for n in (4, 6, 4099, 4100, 5163, 5164, 5165, len(path)-2, len(path)-1):
            yield sense, n


def verify_report(row, station, arrivals):
    observed, reader, stamp, compact, signature = row
    assert observed == station and reader == (D if station % 2 else X)
    assert compact == ("0402" if reader == D else "05")
    assert stamp == arrivals[station] and len(bytes.fromhex(signature)) == 32


def check():
    paths = routes()
    common = paths[1][-5165:]
    with gzip.open(HERE / "catch_clock.json.gz") as f:
        data = json.load(f)
    counts = Counter()
    for row, setting in zip(data["trials"], samples(paths), strict=True):
        sense, start, answers = row
        # The predictor consumes one registered answer at a time.
        channel = iter(answers)

        def observed(station):
            u, _, answer, _, _ = next(channel)
            assert station == u
            return answer

        estimate = interrogate(common, observed)
        assert next(channel, None) is None
        assert (sense, estimate) == setting and len(answers) <= 13
        path = paths[sense]
        assert path[-estimate-1] == start
        arrivals = Counter(path[-estimate:])
        for answer in answers:
            verify_report(answer, answer[0], arrivals)
        counts["trials"] += 1
        counts["reports"] += len(answers)
    expected = ((w, s, u) for w in (3, 4) for s, path in paths.items()
                for u in (1940, 32676965, WITNESS, path[-9]))
    for row, setting in zip(data["controls"], expected, strict=True):
        width, sense, start, report = row
        assert (width, sense, start) == setting
        path = paths[sense]
        verify_report(report, WITNESS, Counter(path[path.index(start)+1:]))
        assert report[2] == int(start in (1940, path[-9]))
        counts["control", report[2]] += 1
    return menu(paths), counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
