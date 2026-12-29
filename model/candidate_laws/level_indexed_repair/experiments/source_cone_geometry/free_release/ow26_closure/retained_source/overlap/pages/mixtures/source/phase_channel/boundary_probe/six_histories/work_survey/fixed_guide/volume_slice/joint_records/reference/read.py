"""Read an earlier common four-outcome reference, then compare two disjoint held windows."""

from fractions import Fraction as F
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REPORTS = run_path(str(HERE.parent / "read.py"))
RECOVERY = run_path(str(HERE.parent / "recovery/read.py"))


def probabilities(counts):
    return tuple(F(v, sum(counts)) for v in counts)


def equal_marginals(p):
    # Pair each measured preparation ab/cd with its measured reversed preparation cd/ab.
    balanced = tuple((a + b) / 2 for a, b in zip(p, reversed(p), strict=True))
    assert balanced[0] + balanced[1] == balanced[0] + balanced[2] == F(1, 2)
    assert balanced[0] + balanced[3] == p[0] + p[3]
    return balanced


def mean(weights, readings):
    return sum(w * y for w, y in zip(weights, readings, strict=True))


def main():
    src, _, panel, original = REPORTS["source"]["source_books"]()
    counts = REPORTS["natural"]("5", (src, panel, original))
    enrolled = RECOVERY["experiment"]()
    assert list(REPORTS["KEYS"]) == ["00/11", "01/10", "10/01", "11/00"]
    data = REPORTS["load"](HERE.parent / "books.json.gz")["5"]
    assert counts["early next"] == counts["ordinary next"] == (2, 1, 1, 2)
    q = probabilities(counts["ordinary next"])
    assert equal_marginals(q) == q
    assert tuple(4 * x for x in q) == (F(4, 3), F(2, 3), F(2, 3), F(4, 3))

    closing_credits = []
    surveys = {}
    # Each reversed preparation and each closing receipt was actually acquired.
    for key in REPORTS["KEYS"]:
        forward = data["cases"][key]["between"]
        reverse = data["cases"]["/".join(reversed(key.split("/")))]["between"]
        bits = tuple(
            REPORTS["CHANNEL"]["donor_bits"](frame, data["hubs"])
            for frame in forward["layers"]
        )
        exchanged = tuple(
            REPORTS["CHANNEL"]["donor_bits"](frame, data["hubs"])
            for frame in reverse["layers"]
        )
        assert exchanged == bits[::-1]
        receipts, _ = REPORTS["report"](
            data, forward["requests"]["normal"], bits[0], data["roster"]
        )
        closing_credits.append(forward["z_start"] + len(receipts))
        assert set(forward["assays"]) == {"left", "right", "late"}
        for guide, columns in forward["assays"].items():
            assert len(columns) == 5 and all(
                len(tapes) == 13 for tapes in columns.values()
            )
            assert columns == surveys.setdefault(guide, columns)
    assert closing_credits == [20, 21, 21, 22]

    changes = []
    differences = []
    clock_changes = []
    for block in ("49-72", "73-96"):
        p, r = [
            probabilities(counts[f"{arm} {block}"]) for arm in ("early", "ordinary")
        ]
        if block == "49-72":
            assert (p, r) == enrolled
        delta = tuple(x - y for x, y in zip(p, r, strict=True))
        differences.append(delta)
        clock_changes.append(mean(delta, closing_credits))
        assert mean(equal_marginals(p), closing_credits) == mean(
            equal_marginals(r), closing_credits
        )
        same_p, same_r = p[0] + p[3], r[0] + r[3]
        units = same_r - same_p  # K_same - K_unlike = -ln(2)
        changes.append(units)
        print(
            block,
            "agreements early/ordinary",
            same_p,
            same_r,
            "mean shift",
            units,
            "x ln(2)",
        )
    assert changes == [F(-13, 72), F(13, 56)]
    assert changes[1] / changes[0] == F(-9, 7)
    discriminant = tuple(
        56 * (b + F(9, 7) * a) for a, b in zip(*differences, strict=True)
    )
    assert discriminant == (-7, 25, -25, 7)
    assert clock_changes == [F(-1, 72), F(15, 56)]
    assert clock_changes[1] / clock_changes[0] == F(-135, 7)
    print("Early minus ordinary in nats:", *(float(x) * log(2) for x in changes))
    print(
        "A common linear response to this signed source alone at fixed ordinary source predicts -9/7."
    )
    print("Measured control (Z's closing credit):", *clock_changes, "ratio -135/7")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
