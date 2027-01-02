"""Integer certificates for receiver interval ratios on three signed flights."""

from collections import defaultdict
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SWITCH = run_path(str(HERE.parent / "switch/read.py"))
RANGE = run_path(str(HERE.parent / "range/read.py"))
X = RANGE["X"]
LIMITS = {
    "order": (57858, 57859),
    "turn": (57858, 57859),
    "split": (68009, 68011),
}


def flights():
    seed, cold, pairs, records = SWITCH["load"]("../two")[1744 - 384]
    assert seed == 1744 and pairs == [[34, 37]]
    slots, hand, lane = X["initial"](seed, 0, cold)
    prefix, final = next((p, z) for k, p, (z,) in records if k == pairs[0])
    ready = X["trace"](hand, slots, lane, [(34,), (37,)], prefix)
    X["trace"](ready, slots, lane, [(26,)], [final])
    paths = {"free": RANGE["route"](final, 26, slots)}
    seeds = SWITCH["load"]("echo")
    assert seeds[0][:2] == [seed, False] and SWITCH["compact"](seeds[0][2]) == cold
    for index, source in ((0, 26), (8, 30)):
        order, settings, (setup, rounds, probe) = seeds[0][3][index]
        assert order == pairs[0] and settings == [1, 1, 5]
        assert [SWITCH["compact"](p) for p in setup] == prefix
        assert SWITCH["compact"](probe) == final
        # Setup ends with the terminal debit at 37. Lane 0 follows.
        _, after = SWITCH["signal"](1744, slots, ready, 0, source, rounds[0])
        signal = SWITCH["compact"](rounds[0][1])
        path = RANGE["route"](signal, source, slots)
        assert after == path[-2]
        paths[str(source)] = path
    assert [len(p) - 1 for p in paths.values()] == [120, 12, 19]
    return paths


def terms(model, paths):
    # Gap i..j runs from the receipt at position i through the receipt at j.
    intervals = defaultdict(list)
    names = {}

    def index(key):
        return names.setdefault(key, len(names))

    for trial, p in paths.items():
        if model == "order" and trial != "free":
            continue
        for station in range(38):
            for i, j in pairwise(RANGE["marks"](p, station)):
                row = []
                for pos in range(i, j):
                    a, b, c = p[pos - 1 : pos + 2]
                    if model == "order":
                        row.append(index(pos))
                    elif model == "turn":
                        row.append(index((a, b, c)))
                    else:
                        row.extend([index(("h", a, b)), index(("f", b, c))])
                intervals[station].append((f"{trial}-{i}-{j}", row))
    return names, intervals


def inequalities(intervals):
    for station in sorted(intervals):
        for a, first in intervals[station]:
            for b, second in intervals[station]:
                if a != b:
                    yield f"{station}:{a}/{b}", first, second


def check():
    paths = flights()
    cert = json.loads((HERE / "intervals.json").read_text())
    for model, (lo, hi) in LIMITS.items():
        names, intervals = terms(model, paths)
        assert len(intervals) == 38
        assert sum(map(len, intervals.values())) == (81 if model == "order" else 87)
        w, short, excess = cert[model], [], [0] * len(names)
        lengths = w["lengths"]
        assert len(lengths) == len(names) and min(lengths) > 0
        weights = w["weights"]
        assert min(weights.values()) > 0
        if model == "split":
            extra = {k for k in weights if ":free-" not in k or "/free-" not in k}
            assert extra == {
                "17:free-5-25/26-1-3",
                "17:free-5-25/26-3-9",
                "18:free-84-102/26-4-6",
                "18:free-84-102/26-6-8",
            }
        assert all(type(d) is int for d in [*lengths, *weights.values()])
        for key, a, b in inequalities(intervals):
            assert 10000 * sum(lengths[i] for i in a) < hi * sum(lengths[i] for i in b)
            if key in weights:
                q = weights[key]
                for i in a:
                    excess[i] += 10000 * q
                for j in b:
                    excess[j] -= lo * q
                short.append(key)
        assert set(short) == set(weights)
        assert min(excess) > 0
        print(
            model,
            f"{lo}/10000 < inf D < {hi}/10000",
            len(short),
            "weighted comparisons",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
