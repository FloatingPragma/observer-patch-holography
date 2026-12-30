"""Decode the local reports and compare four boundary surveys at each ending."""

from fractions import Fraction as Q
from itertools import combinations
from math import log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "apparatus.py"))
LENGTHS = run_path(str(HERE.parents[1] / "held_motion/live_ruler/read.py"))
load = M["LAB"]["load"]
OPS = bytes(i % 8 for i in range(256))


def book(pages, chart, sink):
    LENGTHS["count"](pages, list(chart), chart, sink)
    return {h: bytes.fromhex(pages.get(str(h), "")).translate(OPS) for h in chart}


def counts(tape):
    return tuple(tape.count(i) for i in range(6))


def heights(phases):
    return {
        h: tuple(sum(x) for x in zip(*(counts(p[h]) for p in phases), strict=True))
        for h in phases[0]
    }


def inventory(page):
    net = {}
    for h, word in page.items():
        nout = sum(w < 3 for w in word)
        difference = 2 * nout - len(word)
        if difference:
            net[h] = difference
    return net


def geometry(squared, sites):
    areas = []
    for i, j, k in combinations(sites, 3):
        a, b, c = squared[i, j], squared[j, k], squared[k, i]
        areas.append((2 * (a * b + b * c + c * a) - a * a - b * b - c * c) / 16)
    origin, *rim = sites

    def gram(i, j):
        return (squared[origin, i] + squared[origin, j] - squared[i, j]) / 2

    a, b, c = [gram(i, i) for i in rim]
    e, f, g = [gram(i, j) for i, j in combinations(rim, 2)]
    volume = (a * b * c + 2 * e * f * g - a * g * g - b * f * f - c * e * e) / 36
    assert min(areas) > 0 and volume > 0
    return tuple(areas), volume


def verify(level, raw, training):
    row, chart, sites, dose, local, packet, aggregate = M["calibration"](level)
    a, b, y, z, receiver = sites[:5]
    sink = row["sink"]
    assert raw["silent"] == {}
    assert set(map(int, raw["prior"])) == set(chart)
    opening = load(HERE.parent / "books.json.gz")[str(level)]["opening"][f"{a}/1"][
        "clocks"
    ]
    assert all(raw["prior"][h][0] == tick for h, tick in opening.items())
    pooled = book(training["pooled"], chart, sink)
    assert inventory(pooled) == {a: dose, b: dose}
    for h in (y, z):
        samples = training["samples"][str(h)]
        assert [inventory(book(v, chart, sink)) for v in samples] == [
            {a: dose + 1},
            {b: dose + 1},
        ]
    sensor = M["sensor"](training, y, z)
    assert all(all(v >= 3 for v in pair) for _, pair in sensor.values())
    survey = {96: [], 192: []}
    word_end = []
    final_height = []
    outcomes = {}
    for label, history in raw["runs"].items():
        pulses = [book(v, chart, sink) for v in history["steps"]]
        # Read the detector journals before uncovering the source choices.
        codes = []
        population = []
        for h, stage in ((y, 0), (z, 2)):
            own = b"".join(page[h] for page in pulses)
            pos, bits = sensor[h]
            digit = bits.index(own[pos])
            n = sum(x >= 3 for x in pulses[stage][h])
            assert M["decode"](n, local[h]) == digit
            codes.append(digit)
            population.append(n)
        payments = [inventory(p) for p in pulses]
        sequence = [a, b] if codes[0] == 0 else [b, a]
        sequence += [a, b] if codes[1] == 0 else [b, a]
        assert payments == [{h: dose} for h in sequence]
        assert tuple(map(int, label)) == tuple(codes)
        end1 = heights(pulses[:2])
        assert end1 == {h: counts(w) for h, w in pooled.items()}
        word_end.append(end1)
        final_height.append(heights(pulses))
        reports = [book(page, chart, sink) for page in history["report"]]
        total = sum(b >= 3 for page in reports for b in page[receiver])
        # Only the one receiver's total enters this decode.
        possibilities = [
            bits for bits, (lo, hi) in aggregate.items() if lo <= total <= hi
        ]
        assert possibilities == [tuple(codes)]
        assert [inventory(p) for p in reports] == [
            {y: (1 + codes[0]) * packet},
            {z: (1 + 2 * codes[1]) * packet},
        ]
        outcomes[label] = (tuple(codes), tuple(population), total)
        for size in survey:
            ds = LENGTHS["table"](
                {"books": history["survey"]}, sites[:4], chart, sink, size
            )
            LENGTHS["gram_check"](ds, sites[:4])
            survey[size].append(
                (
                    tuple(ds[u, v] for u, v in combinations(sites[:4], 2)),
                    *geometry(ds, sites[:4]),
                )
            )
    assert all(v == word_end[0] for v in word_end) and all(
        v == final_height[0] for v in final_height
    )
    assert set(outcomes) == {"00", "01", "10", "11"}
    assert set(v[0] for v in outcomes.values()) == set(M["PAIR"])
    for size, samples in survey.items():
        assert len(set(samples)) == 1
        six, squares, volume = samples[0]
        print(
            level,
            size,
            "boundary",
            sum(map(sqrt, squares)),
            "volume",
            sqrt(volume),
            "squared volume",
            volume,
            "squared lengths",
            six,
        )
    for t in (Q(1, 4), Q(1, 2), Q(3, 4)):
        law = {
            decoded: t / 2 if decoded[0] == decoded[1] else (1 - t) / 2
            for decoded, counts, received in outcomes.values()
        }
        assert all(
            sum(p for pair, p in law.items() if pair[i] == k) == Q(1, 2)
            for i in (0, 1)
            for k in (0, 1)
        )
        joint = -sum(p * log(p) for p in law.values())
        assert abs(joint - (log(2) - t * log(t) - (1 - t) * log(1 - t))) < 1e-13
    print(
        "two clocks and report",
        level,
        sites[:5],
        "budgets",
        dose,
        packet,
        "local fixed cuts",
        sensor,
        "readings",
        outcomes,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    standards = load(HERE / "training.json.gz")
    for level in (1, 2):
        verify(level, data[str(level)], standards[str(level)])
