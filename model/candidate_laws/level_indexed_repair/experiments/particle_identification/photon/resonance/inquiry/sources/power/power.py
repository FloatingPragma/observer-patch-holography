"""Score 82 receipt credits; optionally reacquire the equal-count held comparisons."""

from collections import Counter
from functools import cache
from fractions import Fraction
from itertools import combinations
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
RESONANCE = SOURCE.parents[1]
opt = runpy.run_path(str(RESONANCE / "read.py"))
HOLD = (1940, 2035, 1947)


@cache
def primary():
    with gzip.open(SOURCE / "books.json.gz") as f:
        return json.load(f)


def analysis():
    data = primary()
    assert len(data["cases"]) == 18
    readings = {}
    for station, row in data["cases"].items():
        words = row["inquiry"]
        payers = opt["incoming"](words, data["rosters"], 160)[:82]
        assert len(payers) == 82
        times = [i for i, v in enumerate(payers, 1) if v == 417]
        lags = Counter(y - x for x, y in combinations(times, 2))
        center, radius = Fraction(len(times)), Fraction(0)
        for lag, n in lags.items():
            re, _, err = opt["moment"](4, lag)
            center += 2 * n * re
            radius += 2 * n * err
        readings[int(station)] = (payers, times, center, radius)
    orig, other = readings[1940], readings[2035]
    assert readings[1947] == orig and len(orig[1]) == len(other[1]) == 27

    def prefix(owners):
        return next(
            (k for k, (a, b) in enumerate(zip(orig[0], owners, strict=True)) if a != b),
            82,
        )

    ranked = sorted(
        (prefix(o), u)
        for u, (o, t, _, _) in readings.items()
        if u not in (1940, 1947) and len(t) == 27
    )
    assert ranked[-1] == (67, 2035)
    assert set(orig[1]) - set(other[1]) == {69} and set(other[1]) - set(orig[1]) == {68}
    assert orig[2] + orig[3] < 3 < other[2] - other[3]
    # The same spectrum calibrates both trains. Shared pair contributions
    # cancel before errors are bounded on the remaining signed lag counts.
    delta = Counter(b - a for a, b in combinations(other[1], 2))
    delta.subtract(b - a for a, b in combinations(orig[1], 2))
    center = sum(2 * n * opt["moment"](4, k)[0] for k, n in delta.items())
    radius = sum(2 * abs(n) * opt["moment"](4, k)[2] for k, n in delta.items())
    assert center - radius > Fraction("0.91533") and center + radius < Fraction(
        "0.94565"
    )
    return readings


def verify(reports):
    readings = analysis()
    assert set(reports) == set(map(str, HOLD))
    for station in HOLD:
        _, t, c, r = readings[station]
        prefix = primary()["cases"][str(station)]["inquiry"]
        assert len(opt["incoming"](prefix, primary()["rosters"], 1601)) == 82
        source = reports[str(station)]
        assert set(source) == {"coherent", "reset"}
        for kind, expected in (
            ("coherent", opt["threshold"](c, r, Fraction(3))),
            ("reset", len(t) > 3),
        ):
            assert opt["bit"](source[kind], primary()["rosters"]) == expected
        print(
            f"{station}: {len(t)} drives; [{float(c - r):.6f}, {float(c + r):.6f}]; "
            f"normalized [{float((c - r) / len(t) ** 2):.8f}, {float((c + r) / len(t) ** 2):.8f}]."
        )


def acquire(radius, reverse, unit):
    src = runpy.run_path(str(SOURCE / "acquire.py"))
    base = src["LAB"]
    native = base["LAB"]
    reports = {}
    for station in HOLD:
        mesh, loc = base["opening"](radius, station)
        bank = native["Settlement"](mesh).advance(reverse=reverse)
        assert (
            native["BENCH"]["words"](bank)
            == primary()["cases"][str(station)]["capture"]
        )
        grant = {loc(160): 38}
        bank = native["reserve"](bank, grant)
        native["advance_reserved"](bank, grant, limit=0)
        while bank.credit[loc(160)] < 82:
            assert not bank.settled
            bank.advance(limit=1, reverse=reverse)
        assert (
            native["BENCH"]["words"](bank)
            == primary()["cases"][str(station)]["inquiry"]
        )
        assert int(bank.credit[loc(160)]) == (83 if station == 2035 else 82)
        # Native service commits both simultaneous receipts together. Latch
        # on credit 82 even when 83 already exists by the next reporting cut.
        amp = 0j
        hits = credit = 0
        for word in bank.words(loc(160)):
            if word >= 3:
                credit += 1
                amp *= unit
                if bank.priority[loc(160), word - 3] == loc(417):
                    amp += 1
                    hits += 1
                if credit == 82:
                    break
        assert credit == 82 and hits == 27
        reportable = native["reserve"](bank, {loc(160): 4, loc(1606): 4})
        reports[str(station)] = {
            k: native["report"](reportable, loc, bit)
            for k, bit in (("coherent", abs(amp) ** 2 > 3), ("reset", hits > 3))
        }
    return reports


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"], ["--record"]):
        raise SystemExit("Enable assertions; --acquire replays both native collars.")
    path = HERE / "reports.json"
    if sys.argv[1:]:
        step = runpy.run_path(str(RESONANCE / "acquire.py"))["radial_step"]()[4]
        data = acquire(61, False, step)
        assert data == acquire(79, True, step)
        if sys.argv[1:] == ["--record"]:
            with path.open("x") as f:
                f.write(json.dumps(data, indent=2, sort_keys=True) + "\n")
        assert data == json.loads(path.read_text())
    verify(json.loads(path.read_text()))
