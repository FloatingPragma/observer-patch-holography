"""Cross-check two phase meters against original bounded Level 202 payment books."""

from collections import Counter, deque
from gzip import decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
RACE = HERE.parents[2] / (
    "source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/"
    "source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
    "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
    "work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race"
)
M = run_path(str(HERE / "meter.py"))
Meter, Grid = M["Meter"], M["Grid"]
A, C, B = "3,3,0,0,0", "4,0,1,0,1", "4,1,1,0,0"
READERS = 3, 21, 65
SMALL = (7, 9, 16, 18, 20, 29, 33, 35, 37, 52, 54, 56, 58, 60, 75, 79, 81,
         83, 85, 87, 104, 108, 110, 112, 114, 145, 147)


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def snapshots(root, words, roster, meters):
    """Select the cuts by matching actual payments. Only the settings go to a meter."""
    books = {int(k): deque(bytes.fromhex(w)) for k, w in words.items()}
    panel = {}
    u = root
    yield u, tuple(0 for _ in meters)
    while books[u]:
        door = books[u].popleft()
        assert door < 3
        if u in panel:
            first, last = panel[u]
            assert door == (last + 1) % 3
        else:
            first = door
        panel[u] = first, door
        v = roster[u][0][door]
        if v == 6452:  # Enrolled collector. There is only an issue at this end.
            yield v, tuple(m.reading(panel) for m in meters)
            break
        receipt = books[v].popleft()
        assert 3 <= receipt < 6 and roster[v][1][receipt-3] == u
        yield v, tuple(m.reading(panel) for m in meters)
        u = v
    assert not any(books.values())


def differences(series, receiver):
    """Score all ordered cuts of one flight against the full books."""
    unit, local, rounded = series
    moves = unit.register()

    def compare(first, last):
        delta = last[0] - first[0]
        x, y, steps = unit.locate(delta, moves)
        assert rounded.locate(last[2]-first[2]) == (x, y, steps)
        issues = local.cost(last[1]-first[1], x, y)
        return x, y, steps, issues - int(x == receiver) + int(y == receiver)

    return compare


def radar(data, prefix):
    pairs = load(RACE.parent / "books.json.gz",
                 "5849bb15cb114ff95ea14528dcc294801dada5e984fac7fa28810a76dfeacde1")
    shots = load(RACE / "radar.json.gz",
                 "c6b0dcb3b911f6781ad5b0f25bb4ec106dfd5c75398e33d38119164ae0e165a0")
    counts = Counter()
    seen = set()
    for label in (A, C, B):
        roster = {int(k): v for k, v in data[label][2].items()}
        graph = {u: roster[u][0] for u in SMALL}
        unit = Meter(graph)
        assert unit.pair_count() == 406
        grid = Grid(unit, 22)
        grid.calibrate()
        series = unit, Meter(graph, 16), grid
        compare = differences(series, 16)
        start = sum(t >= 3 for t in bytes.fromhex(prefix[label]["16"]))
        for u in (81, 33, 52):
            case = (shots[label][str(u)] if u != 52 else
                    pairs["pairs"][label]["52/7"]["shots"][0])
            route, values = zip(*snapshots(u, case["books"], roster, series), strict=True)
            assert route[-1] == 118 and set(route[:-1]) <= set(SMALL)
            if label == A:
                seen.update(route[:-1])
            points = (*route[:-1], None)
            credits = [route[1:j+1].count(16) for j in range(len(route))]
            for i, j in permutations(range(len(route)), 2):
                x, y, steps, paid = compare(values[i], values[j])
                a, b = points[i], points[j]
                assert (x, y) == ((a, b) if a != b else (None, None))
                assert (steps, paid) == (j-i, credits[j]-credits[i])
                counts["equal endpoints"] += int(a == b)
                counts["ordered"] += 1
            if u != 52:
                marks = case["marks"][f"{u}/16"]
                reports = [compare(values[0], v)[-1] for h, v in
                           zip(route[1:], values[1:], strict=True) if h == u]
                assert reports
                counts['opening reports'] += reports.count(0)
                assert [start + n for n in reports] == marks[-len(reports):]
                counts["launcher reports"] += len(reports)
            counts["steps"] += len(route)-1
    assert seen == set(SMALL)
    return dict(counts)


def survey(data, prefix):
    counts, groups = Counter(), {}
    active, sites, first, _ = data[A]
    assert (active, len(sites)) == (6426, 161)
    chart = {u: first[str(u)][0] for u in sites}
    unit = Meter(chart)
    assert unit.pair_count() == 13203
    grid = Grid(unit, 37)
    grid.calibrate()
    meters = [grid, Grid(unit, 9)] + [Grid(Meter(chart, u), 9) for u in (*READERS, 8)]
    for label, (size, occupied, roster, rows) in data.items():
        assert size == active and occupied == sites
        assert set(map(int, rows)) == set(sites) - set(READERS)
        roster = {int(k): v for k, v in roster.items()}
        assert chart == {u: roster[u][0] for u in occupied}
        if label == A:
            # One delivered payment to a vacancy. A one-door reset error can
            # reverse the inferred order even with a valid displacement code.
            assert rows["109"][0] == {"109": "00", "80": "04"}
            assert roster[109][0][0] == 80 and 80 not in chart
            good = grid.reading({109: (0, 0)})
            bad = grid.reading({109: (2, 0)})
            assert grid.locate(good) == (109, None, 1)
            assert grid.locate(bad) == (None, 109, -1)
        base = sum(t >= 3 for t in bytes.fromhex(prefix[label]["8"]))
        for name, (words, marks) in rows.items():
            root = int(name)
            route, series = zip(*snapshots(root, words, roster, meters), strict=True)
            assert route[-1] not in chart and set(route[:-1]) <= chart.keys()
            counts["collector"] += int(route[-1] == 6452)
            for j, snapshot in enumerate(series[1:], 1):
                dest = route[j] if j < len(route)-1 else None
                expected = (root, dest) if root != dest else (None, None)
                assert grid.locate(snapshot[0]) == (*expected, j)
                assert grid.locate(-snapshot[0]) == (*expected[::-1], -j)
                counts["returns"] += int(root == dest)
                counts["steps"] += 1
            indices = {u: [j for j in range(1, len(route)) if route[j] == u] for u in READERS}
            assert len(marks) == len(indices[65])
            for j, mark in zip(indices[65], marks, strict=True):
                issued = meters[-1].cost(series[j][-1], root, 65)
                fresh = issued - int(root == 8)
                assert fresh == route[1:j].count(8) == max(0, mark - base)
                counts["fresh"] += int(fresh > 0)
                counts["older"] += int(mark < base)
                counts["reports"] += 1
            counts["launches"] += 1
            counts["complete"] += int(all(len(x) >= 3 for x in indices.values()))
            for u, ids in indices.items():
                if len(ids) < 3:
                    continue
                a, b, c = ids[:3]
                costs = []
                for i, j in ((a, b), (b, c)):
                    values = []
                    for m, x, y in zip(meters[1:], series[i][1:], series[j][1:], strict=True):
                        n = m.closed(y-x)
                        assert m.closed(x-y) == -n
                        values.append(n)
                    assert values[0] == j-i
                    assert values[1:] == [route[i+1:j+1].count(v) for v in (*READERS, 8)]
                    counts["gaps"] += 1
                    costs.append((values[0], values[0] + values[-1]))
                (s, t), (p, q) = costs
                counts["changed ratios"] += int(s*q != p*t)
                # Compare the same ordinary history at this receiver up to the third credit.
                word = bytes.fromhex(words[str(u)])
                stop = [k+1 for k, op in enumerate(word) if op >= 3][2]
                groups.setdefault((label, u, word[:stop]), set()).add((s, p))
    counts["groups"] = len(groups)
    counts["different gaps"] = sum(len(v) > 1 for v in groups.values())
    return dict(counts)


def check():
    data = load(RACE / "rotation/launches.json.gz",
                "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534")
    prefix = load(RACE / "gateway_prefix.json.gz",
                  "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9")
    assert set(data) == set(prefix) == {A, B, C}
    return radar(data, prefix), survey(data, prefix)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
