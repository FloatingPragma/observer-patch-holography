"""Date a second crest on a different paid contact, using archived local books."""

import gzip
import json
from pathlib import Path
from runpy import run_path


SOURCE = Path(__file__).resolve().parents[1]
READER = run_path(str(SOURCE / "read.py"))
RIG = READER["RIG"]


def payloads(raw, word, op):
    return [byte // 8 for byte, direction in zip(raw, word, strict=True)
            if direction == op]


def read_station(row, words, ids, contacts, station):
    """Check every outgoing date tick at its receiver and each optical clock receipt."""
    local = words[station]

    def charges(point, op):
        raw = bytes.fromhex(row["books"][str(ids[point])])
        return payloads(raw, words[point], op)

    outgoing, _, incoming = contacts(station)
    assert charges(station, 0) == charges(outgoing, 3)
    assert charges(station, 5) == charges(incoming, 2)

    intake, output = [], 0
    marks = []
    for event in local:
        if event >= 3:
            intake.append(event)
            continue
        output += int(event == 0)
        if 5 in intake:
            assert len(intake) == len(set(intake))
            marks.append((output, len(intake) - 2))
            if len(marks) == 11:
                return marks
        intake.clear()
    raise AssertionError("missing closing issue at eleventh intake")


def check():
    comparisons = 0
    rows = {}
    for archive, paths in (("train", RIG["TRAIN"]), ("long_train", RIG["LONG_TRAIN"])):
        with gzip.open(SOURCE / (archive + ".json.gz")) as stream:
            runs = json.load(stream)
        assert set(runs) == {f"202/44/{window}/{delay}"
                             for window in (0, 1) for delay in (0, 1)}
        ids, _, contacts = RIG["layout"](202, paths)
        for key, arms in runs.items():
            readings = {}
            for arm in ("blank", "both", "swapped"):
                row = arms[arm]
                words = READER["books"](202, row, paths)
                readings[arm] = [read_station(row, words, ids, contacts, station)
                                 for station in RIG["STATIONS"]]
            assert readings["both"] == readings["swapped"]
            assert all(value == 0 for marks in readings["blank"] for _, value in marks)
            assert all(marks[-1][0] > marks[0][0] for marks in readings["blank"])

            def crests(marks):
                return [(tick, out) for tick, (out, value) in enumerate(marks, 1)
                        if value == 1]

            near, middle, far = readings["both"]
            first, second = crests(near)
            gap = second[0] - first[0]
            assert gap == second[1] - first[1] > 0
            # Stop at the first far crest, and forecast before reading the next.
            far_tick, far_out = next((i, out) for i, (out, value) in enumerate(far, 1)
                                     if value == 1)
            predicted = far_out + gap
            assert crests(far)[1:] == [(far_tick + gap, predicted)]
            for marks in (near, middle, far):
                (t1, d1), (t2, d2) = crests(marks)
                assert t1 == d1 + 1 and t2 - t1 == d2 - d1 == gap
                comparisons += 1
            delay = int(key.split("/")[-1])
            result = gap, far_tick, far_out, predicted
            assert rows.setdefault((archive, delay), result) == result
            if archive == "train" and not delay:
                assert far[5:7] == [(6, -1), (6, 1)]
    assert comparisons == 24
    for case, result in rows.items():
        print(*case, "near gap, far first intake, far first issue count, predicted second:", *result)
    print("24 station comparisons; all eight far predictions, swapped trains and blanks verified")


if __name__ == "__main__":
    check()
