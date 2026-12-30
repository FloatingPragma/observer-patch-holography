"""Test the far forecast against local intakes, witnessed jobs and source controls."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]
BASE = run_path(str(SOURCE / "read.py"))
RIG = BASE["RIG"]
ARMS = {
    "blank": (),
    "first_two": (0, 1),
    "third_only": (2,),
    "three": (0, 1, 2),
    "reversed": (2, 1, 0),
}


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def score(row, paths, arm, delay):
    ids, _, contacts = RIG["layout"](202, paths)
    words = BASE["books"](202, row, paths)
    expected = [
        (ids[u], ids[v]) for j in ARMS[arm] for u, v in zip(paths[j], paths[j][1:])
    ]
    assert expected == [tuple(map(int, t[:2])) for t in row["early"]]
    offsets = Counter({int(u): n for u, n in row["cut"].items()})
    for ticket, edge in zip(row["early"], expected, strict=True):
        for i, (op, u) in enumerate(zip(ticket[2:4], edge, strict=True)):
            raw = bytes.fromhex(row["books"][str(u)])
            assert raw[offsets[u]] == op and op // 3 == i
            offsets[u] += 1
    cut = words[RIG["CENTRE"]][: row["cut"][str(ids[RIG["CENTRE"]])]]
    assert cut.count(4) == delay
    stations = []
    for point in RIG["STATIONS"]:

        def labels(loc, op):
            raw = bytes.fromhex(row["books"][str(ids[loc])])
            return [
                k // 8 for k, event in zip(raw, words[loc], strict=True) if event == op
            ]

        for i, v in enumerate(contacts(point)):
            assert labels(point, 3 + i) == labels(v, i)
            assert labels(point, i) == labels(v, 3 + i)
        out = 0
        intake = []
        marks = []
        for op in words[point]:
            if op >= 3:
                intake.append(op)
                continue
            out += int(op == 0)
            if 5 in intake:
                assert len(intake) == len(set(intake))
                marks.append((out, len(intake) - 2))
                if len(marks) == 14:
                    break
            intake.clear()
        assert len(marks) == 14
        stations.append(marks)
    return stations


def check():
    original = load(SOURCE / "train.json.gz")
    baseline = load(HERE / "books.json.gz")
    wider = load(HERE / "wider.json.gz")
    readings = {}
    for name, row in baseline.items():
        gap, rev, delay, arm = name.split("/")
        readings[44, int(gap), int(rev), int(delay), arm] = row
        if arm == "first_two":
            previous = original[f"202/44/{rev}/{delay}"]["both"]
            assert all(row["books"][u] == v for u, v in previous["books"].items())
            assert (
                row["early"] == previous["early"] and row["total"] == previous["total"]
            )
    for name, row in wider.items():
        radius, rev, arm = name.split("/")
        readings[int(radius), 4, int(rev), 1, arm] = row
    by_setting = sorted({key[:-1] for key in readings})
    assert len(by_setting) == 12 and len(readings) == 60
    misses = []
    for radius, gap, rev, delay in by_setting:
        x = 6 if gap == 2 else 9
        paths = RIG["TRAIN"] + (tuple((a - x, b) for a, b in RIG["TRAIN"][0]),)
        rows = {arm: readings[radius, gap, rev, delay, arm] for arm in ARMS}
        assert len(set(r["total"] for r in rows.values())) == 1
        full = {arm: score(row, paths, arm, delay) for arm, row in rows.items()}
        assert rows["three"]["books"] == rows["reversed"]["books"]
        near, mid, far = full["three"]

        def crests(marks):
            return [(i, v) for i, (v, a) in enumerate(marks, 1) if a == 1]

        n, m, f = map(crests, (near, mid, far))
        assert len(n) == len(m) == 3 and [k for k, v in n] == [
            1 + delay,
            3 + delay,
            3 + delay + gap,
        ]
        assert m == [(k + 2, v + 2) for k, v in n]
        assert f[:2] == [(k + 4, v + 4) for k, v in n[:2]]
        measured_gap = n[2][0] - n[1][0]
        forecast = f[1][1] + measured_gap
        if len(f) == 3:
            assert f[2] == (f[1][0] + measured_gap, forecast)
        else:
            assert len(f) == 2
            misses.append((radius, gap, rev, delay))
        expected_date = f[1][0] + measured_gap
        for j, (blank, two, three) in enumerate(
            zip(full["blank"], full["first_two"], full["three"], strict=True)
        ):
            assert all(val == 0 for _, val in blank)
            peak = 1 + 2 * j + delay
            train = {}
            for k in (peak, peak + 2):
                train.update({k: 1, k + 1: -1})
            assert [a for v, a in two] == [train.get(k, 0) for k in range(1, 15)]
            final = peak + 2 + gap
            failed = radius == 44 and delay == 1 and gap == 4 and j == 2
            train.update({final: -1} if failed else {final: 1, final + 1: -1})
            assert [a for v, a in three] == [train.get(k, 0) for k in range(1, 15)]
        solo = full["third_only"][2]
        peak = expected_date
        expected = {peak: 1, peak + 1: -1}
        if radius == 44 and gap == 4:
            expected = {}
        if (radius, gap, delay) in ((44, 2, 1), (52, 4, 1)):
            expected = {peak: -1}
        assert [a for v, a in solo] == [expected.get(k, 0) for k in range(1, 15)]
        print(
            radius,
            gap,
            rev,
            delay,
            "near gap",
            measured_gap,
            "far issue forecast",
            forecast,
            "observed",
            f[2:] or "no crest",
        )
    assert misses == [(44, 4, 0, 1), (44, 4, 1, 1)]
    return len(by_setting), len(misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    run_path(str(HERE / "clock.py"))["score"]()
