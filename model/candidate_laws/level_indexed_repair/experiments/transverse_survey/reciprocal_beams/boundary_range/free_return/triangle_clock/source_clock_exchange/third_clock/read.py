"""Read source-gap brackets, validate native fronts and verify the actual face itineraries."""

from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from math import log, prod, sqrt
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
survey = run_path(str(HERE / "survey.py"))["survey"]
geometry = run_path(str(HERE / "itineraries.py"))


def native_bracket(native, pair, mute=None):
    origin, peer = native["start"]
    own, foreign = native["fronts"]
    if mute == "return":
        own = [0] * len(own)
    elif mute == "outward":
        foreign = [0] * len(foreign)
    a, b = pair

    def received(mark):
        i = bisect_left(foreign, mark)
        return peer + i + 1 if i < len(foreign) else None

    def fresh(credit):
        return credit if credit > peer else None

    lo, hi = fresh(own[a - origin - 1]), received(b)
    first, last = received(a), fresh(own[b - origin - 1])
    outer = hi - lo if None not in (lo, hi) else None
    inner = last - first if None not in (first, last) and last >= first else None
    return dict(outer=outer, inner=inner, credits=[lo, hi, first, last])


def checked_paths(steps, pair, target):
    frontier = geometry["itineraries"](steps, pair)
    n, repeated = geometry["closed_tours"](steps, pair)
    tour = geometry["certify"](steps, repeated, pair)
    assert len(tour["tours"]) == n
    # The four positive coefficients multiply to the quantity below the
    # fourth root in AM-GM. Rational fifths suffice for the reported bounds.
    options = []
    for v in frontier:
        if target and v != (5, 3, 7):
            continue
        coeffs = [sum(v) - c for c in v]
        for i in range(1, 5 * min(coeffs)):
            t = Q(i, 5)
            options.append((t * prod(c - t for c in coeffs), t, v))
    product, t, v = max(options)
    weighted = geometry["certify"](steps, frontier[v], pair)
    assert weighted["sides"] == list(v)
    st = 16 * sqrt(product)
    summary = dict(tours=n, tourEnds=tour["tours"], sideCounts=list(v),
                   amgmSplit=str(t), amgmProduct=str(product), areaCoefficient=st,
                   weightedPathTransfers=len(weighted["tickets"]))
    return summary, dict(repeated=tour, weighted=weighted)


def run():
    raw = json.loads(gzip.decompress((HERE / "fronts.json.gz").read_bytes()))
    registration = json.loads((HERE.parent / "readings.json").read_text())
    cases, certificates = {}, {}
    reference_clocks = set()
    for seed, mask in [(1503, 11), *((1502, i) for i in range(16))]:
        target = seed == 1503
        pair = registration[str(seed)][str(mask)]["faceTour"]["sourceCredits"]
        assert pair[1] == pair[0] + 1
        steps, bounds, sites = survey(seed, mask, pair)
        row = {}
        ones = {h for h, v in bounds.items() if v["outer"] == 1}
        if target:
            reference_clocks = ones
            row["workingHomesIncludingSource"] = len(sites)
            row["largestFreshInner"] = max((v["inner"] or 0, h) for h, v in bounds.items())
        row["singleFreshOuter"] = len(ones)
        row["originalSingleOuterRetained"] = len(ones & reference_clocks)
        key = f"{seed}/{mask}"
        if key in raw:
            panel = raw[key]
            enrolled = {int(h) for h in panel}
            if target:
                assert enrolled == {h for h, v in bounds.items()
                                    if h % 2 and (v["outer"] == 1 or (v["inner"] or 0) >= 11)}
            else:
                assert enrolled == {15, 25, 47}
            for h in enrolled:
                native = panel[str(h)]
                assert native_bracket(native, pair) == bounds[h]
                for mute in ("outward", "return"):
                    off = native_bracket(native, pair, mute)
                    assert off["outer"] is None and off["inner"] is None
            row["nativeReenrollments"] = len(enrolled)
        row["sourceCredits"] = pair
        row["clockReadings"] = {str(h): bounds[h] for h in (15, 25, 30, 47)}
        row["face"], certificates[key] = checked_paths(steps, pair, target)
        cases[key] = row
    original = cases["1503/11"]
    assert original["singleFreshOuter"] == 379
    assert original["clockReadings"]["25"]["outer"] == 1
    assert original["face"]["amgmProduct"] == "612864/625"
    held_odd = [row for key, row in cases.items() if key.startswith("1502/")
                and int(key.split("/")[1]).bit_count() % 2]
    # The supplied half-group area bound is mean(A_odd) >= ln(3)/(2 eta).
    # Applying the weakest individual coefficient avoids assuming how that
    # nonnegative area is distributed on the individual preparations.
    weakest = min(Q(row["face"]["amgmProduct"]) for row in held_odd)
    assert weakest == Q(240219, 625)
    limits = dict(
        minimumSourceTimeMinusTwoRangesPlanck=sqrt(
            16 * log(3) * original["face"]["areaCoefficient"]),
        minimumHeldOddGroupRMSTimePlanck=sqrt(2 * log(3) * 16 * sqrt(weakest)),
        heldOuterAt25=dict(Counter(str(cases[f"1502/{m}"]["clockReadings"]["25"]["outer"])
                                   for m in range(16))),
    )
    return dict(cases=cases, conditionalLimits=limits), certificates


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    summary, paths = run()
    report = json.dumps(summary, indent=2) + "\n"
    detail = json.dumps(paths, separators=(",", ":")).encode()
    public = HERE / "readings.json"
    archive = HERE / "paths.json.gz"
    if args.record:
        public.write_text(report)
        archive.write_bytes(gzip.compress(detail, mtime=0))
    assert public.read_text() == report and gzip.decompress(archive.read_bytes()) == detail
    print("Confirmed third-clock enclosures and all seventeen same-source area tests.")
