"""Transfer an optional duration for one reference credit through the measured clocks."""

import argparse
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def credit_counts(shot, chart, homes):
    counts = {}
    for home in homes:
        page = bytes.fromhex(shot["words"][str(home)])
        pilot = 3 + max(i for i, h in enumerate(chart[home][1]) if h in chart)
        marks = [j for j, b in enumerate(page) if b % 8 == pilot]
        credits = {
            sum(b % 8 >= 3 for b in page[x + 1 : y + 1])
            for x, y in zip(marks, marks[1:])
        }
        assert len(marks) >= 2 and len(credits) == 1
        counts[home] = credits.pop()
    return counts


def main(ref_seconds):
    if not ref_seconds.is_finite() or ref_seconds <= 0:
        raise ValueError("The supplied reference duration must be finite and positive")
    for level in (2, 202):
        record = R["load"](HERE / f"triangle-{level}.json.gz")
        if level == 2:
            raw = R["load"](HERE.parents[4] / "late.json.gz")["2"]
            chart = {int(h): v for h, v in raw["chart"].items()}
            cases = {k: ((276, 283, 440), shots) for k, shots in record.items()}
            ref = 1
        else:
            chart = {int(h): v for h, v in record["chart"].items()}
            cases = {
                k: ((v["homes"][1], v["homes"][0], v["homes"][2]), v["pulses"])
                for k, v in record["cases"].items()
            }
            ref = 0
        for key, (homes, shots) in cases.items():
            counts = {}
            for s in shots:
                a, b = s["path"][0], s["path"][-1]
                dist, _, _ = R["transfer"](s, chart, common=True)
                assert 2 * dist == len(s["path"]) - 1
                for h, n in credit_counts(s, chart, (a, b)).items():
                    assert counts.setdefault(h, n) == n
            measured = tuple(counts[h] for h in homes)
            assert measured == ((2, 3, 3) if level == 2 else (3, 3, 3))
            relative = [Fraction(measured[ref], n) for n in measured]
            period = ref_seconds * measured[ref]
            unit = Decimal(299792458) * period / 2
            print(
                level,
                key,
                "mean local credit / reference credit:",
                *map(str, relative),
                "assumed seconds per pilot",
                period,
                "assumed metres per adjacent radar unit",
                unit,
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seconds-per-reference-credit", type=Decimal, required=True)
    opts = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    main(opts.seconds_per_reference_credit)
