"""Verify every paid contact against its peer and score only the designated books."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def payments(books, rosters, mark):
    received, issued = Counter(), Counter()
    for name, tape in books.items():
        u = int(name)
        sides = rosters[name]
        for w in bytes.fromhex(tape):
            assert w >> 3 == mark
            op = w & 7
            assert op < 6
            if op < 3:
                issued[u, sides[op]] += 1
            else:
                received[sorted(sides)[op - 3], u] += 1
    assert issued == received
    return issued


def score():
    d = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    upstream = {}
    for j in range(6):
        for turn in (-1, 1):
            old = prior["books"][f"{j}/{turn}/open"]
            edges = payments(old, prior["rosters"], 0)
            assert edges[167, 160] == 1
            del edges[167, 160]
            upstream[j, turn] = edges

    outputs = (162, 164)
    fresh = defaultdict(set)
    echo = {}
    early = {}
    for key, tape in d["cases"].items():
        parts = key.split("/")
        if parts[0] == "calibrate-clock":
            distance, signal = map(int, parts[1:])
            reference = d["reference"][: distance + 1][::-1]
            expected = (
                upstream[0, 1] if signal else Counter(zip(reference, reference[1:]))
            )
            assert payments(tape, d["rosters"], 0) == expected
            assert tape["160"] == ("04" if signal else "03")
            continue
        mode = parts[0]
        j, turn, setting, mark = map(int, parts[1:])
        incoming = upstream[j, turn]
        edges = payments(tape, d["rosters"], mark)
        extra = Counter()
        if mode == "fresh":
            out = outputs[setting]
            extra.update([(160, 167), (167, out)])
            records = tuple(tape.get(str(u), "") for u in (160, 167, *outputs))
            fresh[setting, mark].add(records)
            assert (
                tape[str(out)] == ("0b" if mark else "03")
                and str(outputs[1 - setting]) not in tape
            )
        elif mode == "echo":
            target = 160 if j in (0, 1, 5) else 1984
            extra.update([(160, 1601), (1601, target)])
            expected = "040205" if target == 160 else "0402"
            assert tape["160"] == expected
            assert tape["1601"].endswith("0300" if target == 160 else "0302")
            echo[j, turn] = int(target == 160)
        else:
            assert mode == "clock"
            path = d["reference"][: setting + 1][::-1]
            assert all(
                u not in {v for edge in incoming for v in edge} for u in path[:-1]
            )
            extra.update(zip(path, path[1:]))
            early[j, turn, setting] = int(tape["160"] == "0403")
            assert tape["160"] == ("0403" if incoming.total() < setting else "0304")
        assert edges == incoming + extra
    assert len(fresh) == 4 and all(len(rows) == 1 for rows in fresh.values())
    equal_time = [upstream[j, -1].total() for j in (0, 2)]
    assert equal_time == [18, 18] and [echo[j, -1] for j in (0, 2)] == [1, 0]

    def axis_average(x, axis):
        return Fraction(sum(x[j, t] for j in (axis, axis + 3) for t in (-1, 1)), 4)

    echo_rates = [axis_average(echo, i) for i in range(3)]
    assert echo_rates == [Fraction(1, 2)] * 3
    clock_rates = {
        d: [
            axis_average({(j, t): early[j, t, d] for j in range(6) for t in (-1, 1)}, i)
            for i in range(3)
        ]
        for d in (18, 24)
    }
    assert clock_rates == {
        18: [0, Fraction(1, 4), Fraction(1, 4)],
        24: [1, Fraction(3, 4), Fraction(1, 2)],
    }
    return dict(
        exposures=len(d["cases"]),
        common_link=[417, 160],
        fresh_complete_books_160_167_162_164={
            f"{k[0]}/{k[1]}": list(next(iter(v))) for k, v in fresh.items()
        },
        returning_sectors=[0, 1, 5],
        equal_contact_count_example={
            "sectors": [0, 2],
            "turn": -1,
            "count": 18,
            "targets": [160, 1984],
        },
        echo_fractions=list(map(str, echo_rates)),
        signal_first_fraction_by_axis={
            str(k): list(map(str, v)) for k, v in clock_rates.items()
        },
    )


if __name__ == "__main__":
    result = score()
    path = HERE / "readings.json"
    if "--record" in sys.argv:
        path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    else:
        assert json.loads(path.read_text()) == result
    print("88 bilateral books verified, including the clock race and equal-delay echo.")
