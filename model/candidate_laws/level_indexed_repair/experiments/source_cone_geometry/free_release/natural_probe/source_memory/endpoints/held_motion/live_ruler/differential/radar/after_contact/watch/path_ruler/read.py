"""Measure the twelve path legs between two dated visits, in a common work unit."""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MAIN = run_path(str(HERE.parents[1] / "read.py"))
H = 258
SCALE = 10**12


def root_bounds(squared):
    """Rational bounds; a single scale unit is 10^-12 work lengths."""
    numerator, denominator = squared.as_integer_ratio()
    k = isqrt(numerator * SCALE * SCALE // denominator)
    assert k * k * denominator <= numerator * SCALE * SCALE < (k + 1) ** 2 * denominator
    return Q(k, SCALE), Q(k + 1, SCALE)


def measure():
    cases = MAIN["load"](HERE / "rulers.json.gz")
    specimen = MAIN["load"](MAIN["HERE"].parents[5] / "late.json.gz")["2"]
    chart = {int(h): row for h, row in specimen["chart"].items()}
    source, sink = specimen["target"], specimen["sink"]
    baseline = MAIN["load"](HERE.parents[1] / "books.json.gz")["cases"]["direct"]
    path, end = MAIN["R"]["flight"](baseline["flights"][str(H)], H, chart, sink)
    assert source == 276 and end == sink and path[1] == path[13] == (293, 0, H)
    assert set(cases) == {str(i) for i in range(2, 15)}
    legs = [(u, v) for u, _, v in path[2:14]]
    assert len(legs) == 12 and legs[0][0] == legs[-1][1] == H
    receipts = [i for i, (_, _, v) in enumerate(path[:14], 1) if v == H]
    assert receipts == [2, 4, 8, 14]
    assert [cases[str(i)]["credits"] for i in receipts] == [2049, 2050, 2051, 2052]
    delta = cases["14"]["credits"] - cases["2"]["credits"]
    out = {}
    for dose in (48, 96):
        tables = {}
        for gate in range(2, 15):
            row = cases[str(gate)]
            sites = row["sites"]
            expected = (
                {source, *[u for u, _ in legs]}
                if gate in (2, 14)
                else set(legs[gate - 2])
            )
            assert set(sites) == expected
            seen, tip = MAIN["R"]["flight"](row["prefix"], H, chart, sink)
            assert seen == path[:gate] and tip == path[gate - 1][2]
            tables[gate] = MAIN["RULER"]["table"](row, sites, chart, sink, dose)
        first = tables[2]
        assert first == tables[14]
        measured = [tables[gate][u, v] for gate, (u, v) in enumerate(legs, 2)]
        assert measured == [first[u, v] for u, v in legs]
        for u, v in legs:
            MAIN["RULER"]["gram_check"](first, [source, u, v])
        uniform_misses = sum(value != measured[0] for value in measured)
        assert uniform_misses == {48: 4, 96: 10}[dose]
        static = MAIN["RULER"]["table"](
            {"books": baseline["range_books"]}, baseline["sites"], chart, sink, dose
        )
        assert static[source, H] != first[source, H]
        assert first[source, H] == {48: Q(91, 72), 96: Q(41, 32)}[dose]
        if dose == 96:
            assert [static[H, v] for v in (281, 293)] == [Q(95, 144), Q(191, 288)]
            assert [first[H, v] for v in (281, 293)] == [Q(21, 32), Q(2, 3)]
        low, high = map(sum, zip(*(root_bounds(s) for s in measured), strict=True))
        assert high - low == Q(12, SCALE)
        out[dose] = dict(
            squared=measured,
            length=(low, high),
            per_tick=(low / delta, high / delta),
            source_squared=first[source, H],
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for dose, result in measure().items():
        print("Dose", dose, "squared legs", dict(Counter(result["squared"])))
        print("Work length", *result["length"])
        print("Mean per 258 tick", *result["per_tick"])
