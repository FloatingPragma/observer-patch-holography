"""Read the order meter, the free returns and the radar pulse on their own signed books."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
RADAR = run_path(str(HERE.parents[3] / "held_motion/live_ruler/pulse_ruler/read.py"))
LAB = SOURCE["LAB"]
load = LAB["load"]
LABELS = ("00", "01", "10", "11")


def date(word):
    incoming = sum(b % 8 >= 3 for b in word)
    return incoming, len(word) - incoming


def weights(t):
    return {k: (t if k[0] == k[1] else 1 - t) / 2 for k in LABELS}


def moments(first, second, t):
    p = weights(t)
    ex = sum(p[k] * first[k] for k in LABELS)
    ey = sum(p[k] * second[k] for k in LABELS)
    covariance = sum(p[k] * (first[k] - ex) * (second[k] - ey) for k in LABELS)
    variance = sum(p[k] * (second[k] - first[k] - ey + ex) ** 2 for k in LABELS)
    return ex, ey, covariance, variance


def separate(values):
    first = {k: v[0] for k, v in values.items()}
    second = {k: v[1] for k, v in values.items()}
    assert first["00"] == first["01"] and first["10"] == first["11"]
    assert second["00"] == second["10"] and second["01"] == second["11"]
    return first, second


def read_copies(level, row, chart, archive, source, calibration):
    closures = []
    counts = [dict() for _ in range(3)]
    d, z, receiver = archive["sites"][2:]
    dose = str(archive["dose"])
    size = source["sizes"][dose]
    _, original = SOURCE["receiver_words"](size)
    meter = SOURCE["pooled_sensor"](calibration[dose])
    assert SOURCE["decode"](meter, original) == {k: k for k in LABELS}
    for key, run in archive["runs"].items():
        assert run["own"] == size[key]["own"]
        for cut in run["cuts"]:
            for j, h in enumerate((d, z, receiver)):
                path, end = SOURCE["FLIGHT"](
                    cut["paths"][str(h)], h, chart, row["sink"]
                )
                assert path and end == row["sink"]
                counts[j].setdefault(key, []).append(tuple(path))
            for mode, shot in cut["shots"].items():
                expected = {"on": 1, "wait": 2, "mute": None}[mode]
                observed = RADAR["read"](shot, chart)
                assert shot["caller"] == d and shot["mirror"] == archive["mirror"]
                if expected is None:
                    assert observed is None
                else:
                    ticks, credits, legs = observed
                    assert ticks == expected and credits == expected * (4 - level)
                    assert legs == ([d, archive["mirror"]], [archive["mirror"], d])
        last = run["closure"]
        assert RADAR["read"](last, chart) == (
            1,
            4 - level,
            ([d, archive["mirror"]], [archive["mirror"], d]),
        )
        closures.append(last["words"])
    for paths in counts:
        separate(paths)
    assert len({repr(sorted(s.items())) for s in closures}) == 1
    predicted = {
        k: (v[0][0][2] != 447, v[1][0][2] == 419) for k, v in counts[-1].items()
    }
    if level == 2:
        assert predicted == {k: tuple(bool(int(b)) for b in k) for k in LABELS}
    print(
        f"L{level} dose {dose}: all three one-date route distributions fixed by their own bits; "
        f"prompt/delay 1/2 local pilot periods, muted reply absent."
    )


def read_serial(level, row, chart, panel):
    h = panel["receiver"]
    incoming, issued, doors, paths = {}, {}, {}, {}
    for key, run in panel["histories"].items():
        word = bytearray()
        times, returns, first_doors, routes = [], [], [], []
        for i, (piece, page) in enumerate(
            zip(run["source"][::2], run["pulses"], strict=True)
        ):
            word.extend(bytes.fromhex(piece))
            delta = date(word)
            actual = tuple(a + b for a, b in zip(panel["opening"], delta, strict=True))
            assert actual == tuple(run["dates"][i])
            times.append(actual[0])
            path, end = SOURCE["FLIGHT"](page, h, chart, row["sink"])
            assert path and end == row["sink"]
            local = bytes.fromhex(page[str(h)])
            count, paid = date(local)
            assert paid == 1 + count and count == sum(v == h for _, _, v in path)
            assert local[0] % 8 == path[0][1] and path[0][0] == h
            returns.append(count)
            first_doors.append(path[0][2])
            routes.append(tuple(path))
            word.extend(local)
            word.extend(bytes.fromhex(run["source"][2 * i + 1]))
        assert bytes(word) == bytes.fromhex(run["own"])
        incoming[key], issued[key], doors[key], paths[key] = (
            times,
            returns,
            first_doors,
            routes,
        )
    separate(paths)
    turns = separate(doors)
    arrivals = separate(incoming)
    returns = separate(issued)
    measures = []
    for first, second in (arrivals, returns):
        x = first["00"] - first["10"]
        y = second["00"] - second["01"]
        lo, hi = (moments(first, second, t) for t in (Q(1, 4), Q(3, 4)))
        assert lo[:2] == hi[:2]
        assert -lo[2] == hi[2] == Q(x * y, 8)
        assert hi[3] - lo[3] == -Q(x * y, 2)
        measures.append((x, y, first, second, lo, hi))
    if level == 2 and panel["dose"] == 118:
        t0, t1 = incoming["00"], incoming["11"]
        assert (t0[0], t1[0], t0[1], t1[1]) == (1914, 1883, 2153, 2117)
        held = {k: v[1] - v[0] for k, v in incoming.items() if k in ("01", "10")}
        assert (
            held == {"01": t1[1] - t0[0], "10": t0[1] - t1[0]} == {"01": 203, "10": 270}
        )
        assert measures[0][4][1] - measures[0][4][0] == Q(473, 2)
    x, y, *_ = measures[0]
    assert x * y > 0
    u, v, p, q, lo, hi = measures[1]
    assert u != 0 and v != 0
    if level == 2:
        assert turns[0]["00"] == 447 and turns[0]["10"] != 447
        assert turns[1]["00"] == turns[1]["01"]
        expected = {117: (3, 0, 1, 0), 118: (6, 2, 0, 1), 119: (7, 0, 3, 2)}
        assert (p["00"], p["10"], q["00"], q["01"]) == expected[panel["dose"]]
    print(
        f"L{level} dose {panel['dose']}, receiver {h}: free returns "
        f"{p['00']}/{p['10']}, {q['00']}/{q['01']}; covariance at 1/4,3/4 "
        f"{lo[2]},{hi[2]}; variance of elapsed launch credits changes by {-Q(x * y, 2)}."
    )


def main():
    base = load(HERE.parent / "books.json.gz")
    calibration = load(HERE.parent / "calibration.json.gz")
    for name in ("books", "held"):
        for level, panel in load(HERE / f"{name}.json.gz").items():
            row, chart, _ = LAB["panel"](int(level))
            read_copies(int(level), row, chart, panel, base[level], calibration[level])
    for name in ("serial", "middle"):
        for key, panel in load(HERE / f"{name}.json.gz").items():
            level = int(key.split("/")[0])
            row, chart, _ = LAB["panel"](level)
            read_serial(level, row, chart, panel)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
