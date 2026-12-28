"""Find the earliest minimum source dictionary, then apply it at the other opening."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def triples(report):
    counts = [report["bySourceCount"][str(k)]["creditWindows"] for k in range(5)]
    for n in range(1, 4):
        for indices in combinations(range(64), n):
            values = [tuple(row[i] for i in indices) for row in counts]
            if set(values[::2]).isdisjoint(values[1::2]):
                return indices, values
    raise ValueError("No calibrated parity reader within three clock windows")


def check():
    reports = [
        json.loads((HERE / f).read_text())
        for f in ("readings.json", "held-readings.json")
    ]
    windows = {}
    for report in reports:
        idx, values = triples(report)
        assert len(idx) == 3
        windows[str(report["opening"])] = dict(
            grants=[i + 1 for i in idx], byOnes=values
        )
    first = windows["1502"]["grants"]
    transfer = [
        tuple(
            reports[1]["bySourceCount"][str(k)]["creditWindows"][i - 1] for i in first
        )
        for k in range(5)
    ]
    assert len(set(transfer)) == 1
    # For independently renewed signs E[F] = sum_k C(4,k) F(k)
    # (1-t)^k (1+t)^(4-k)/16. Its t^4 coefficient is half the even-minus-odd contrast.
    coeff = {
        str(r["opening"]): {
            name: str(Q(record["evenMinusOdd"]) / 2)
            for name, record in r["comparisons"].items()
        }
        for r in reports
    }
    return dict(
        calibratedThreeWindows=windows,
        heldOnFirstWindows=transfer,
        fourthCoefficient=coeff,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    out = HERE / "comparison.json"
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print(
        "Minimum credit windows checked on both openings and training dictionary applied unchanged."
    )
