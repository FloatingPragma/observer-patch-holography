"""Test the Level 2 changes against direct repetitions on Level 3."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "opposite_read.py"))
LAB = OLD["LAB"]


def clocks(mount, offsets):
    """Use only the two control catchers' own paid receipt streams."""
    stations = (257, 156)
    word = "BAB"*3
    for v in stations:
        assert len({cases[word]["books"][str(v)] for cases in offsets.values()}) == 1
    for side in range(2):
        for tag, expected in (("00", (4, 4, 7)), ("10", (4, 0, 1))):
            assert LAB["panel"](mount, offsets[tag][word]["books"], side) == expected

    def intervals(v, pilot, worker):
        priority = mount["roster"][str(v)][1]
        tick = 3 + priority.index(pilot)
        work = 3 + priority.index(worker)
        row = bytes.fromhex(offsets["00"][word]["books"][str(v)])
        marks = [i for i, t in enumerate(row) if t == tick]
        assert len(marks) == 42
        starts = marks[::7]
        parts = [row[i:j] for i, j in zip(starts, starts[1:])]
        assert all(set(part) == {tick, work} and part.count(tick) == 7 for part in parts)
        return tuple(part.count(work) for part in parts)

    assert intervals(257, 512, 0) == (5, 4, 2, 1, 4)
    assert intervals(156, 159, 133) == (5, 2, 3, 1, 4)


def main():
    old, new = (json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))
                for name in ("opposite", "returns"))
    mount = new["mount"]
    assert set(new["offsets"]) == set(old["offsets"]) and mount["pilots"] == [512, 159]
    clocks(mount, new["offsets"])
    total = 0
    for tag, cases in new["offsets"].items():
        offsets = tuple(map(int, tag))
        for word, case in cases.items():
            LAB["audit"](mount, case, word, False, offsets)
        for side in range(2):
            answers = {w: LAB["panel"](mount, trial["books"], side) for w, trial in cases.items()}
            earlier = {w: LAB["panel"](old["mount"], trial["books"], side)
                       for w, trial in old["offsets"][tag].items()}
            edges, _ = OLD["graph"](earlier)
            assert all(x == OLD["walk"](edges, earlier[""], w) for w, x in answers.items())
            required = set()

            def period(k, word):
                prefix = "A"*k
                start = answers[prefix]
                required.add(prefix)
                for n in range(1, 13):
                    w = prefix+word*n
                    required.add(w)
                    if answers[w] == start:
                        return n
                raise AssertionError("Missing predicted return")

            if tag == "00":
                for w, t in (("BAB", 6), ("BAAAB", 3), ("AAABAB", 4)):
                    assert [period(i, w) for i in range(5)] == [t]*5
            else:
                assert period(0, "BAB") != period(2, "BAB")
            assert required == set(answers)
        total += len(cases)
    print(total, "Level 3 trials reproduce the Level 2 predictions on both panels.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
