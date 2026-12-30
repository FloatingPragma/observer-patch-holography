"""Test a squared-amplitude account of the same periodic inputs and local books."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DRIVE = run_path(str(HERE / "read.py"))
GATES = {0: (63152, 18), 1: (62834, 37)}


def main():
    source = DRIVE["BASE"]["load"](HERE / "books.json.gz")
    comparisons = 0
    for key, arms in source.items():
        for arm, trial in arms.items():
            for parity, (receiver, gate) in GATES.items():
                for shutter in (0, 1):
                    counts = {}
                    for label, shape in DRIVE["PATTERNS"].items():
                        record = trial["trials"][f"{parity}/{label}/{shutter}"]
                        counts[label], _ = DRIVE["inspect"](
                            trial["chart"], record, shape, bool(shutter)
                        )
                    for site in DRIVE["OUT"]:
                        totals = [counts[k][site].total() for k in "ABC"]
                        assert totals[0] == totals[1] == totals[2]
                        first = next(
                            t
                            for t in range(1, 81)
                            if counts["A"][site][t] != counts["B"][site][t]
                        )
                        assert 1 <= first <= 80
                        comparisons += 1
                    if arm == "both":
                        event = [counts[k][receiver][gate] for k in "ABC"]
                        assert event == [1, 0, 1]
                        dark = counts["off"][receiver][gate]
                        print(
                            key,
                            "order",
                            parity,
                            "shutter",
                            shutter,
                            "observer",
                            receiver,
                            "gate",
                            gate,
                            "A/B/C",
                            event,
                            "unfed count",
                            dark,
                        )
    assert comparisons == 32
    print("All 32 outlet comparisons have equal total counts and distinct time bins.")


if __name__ == "__main__":
    assert __debug__
    main()
