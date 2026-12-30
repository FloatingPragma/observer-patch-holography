"""Compare the transferred ruler in both directions, and match the two collars."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def main():
    observed = {}
    for width in (14, 18):
        archive = R["load"](HERE / f"fork-{width}.json.gz")
        chart = {int(h): r for h, r in archive["chart"].items()}
        for name, case in archive["cases"].items():
            y, f, o, p = case["homes"]
            results = {}
            for pulse in case["pulses"]:
                elapsed, _, legs = R["read"](pulse, chart)
                a, b = pulse["caller"], pulse["mirror"]
                predicted = 1 if y in (a, b) else 2
                assert elapsed == predicted + (pulse["mode"] == "wait")
                assert [len(x) - 1 for x in legs] == [predicted, predicted]
                results[a, b, pulse["mode"]] = elapsed
            assert all(
                results[a, b, "on"] == results[b, a, "on"]
                for a, b in combinations((y, f, o, p), 2)
            )
            data = (
                case["ids"],
                case["clocks"],
                [results[p["caller"], p["mirror"], p["mode"]] for p in case["pulses"]],
            )
            if width == 14:
                observed[name] = data
            else:
                assert observed[name] == data
        assert len(archive["cases"]) == 4
    print(
        "96 directed Level 202 ranges, eight delayed replies, matching home clocks on both collars"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
