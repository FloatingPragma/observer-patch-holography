"""Read all nine clocks together, preserving each physical receiver's phases."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
SOLVE = PARENT["SOLVE"]
load = PARENT["load"]


def read(panel, ref):
    allrows = []
    report = {}
    for q in range(3, 12):
        prep = dict(roster=panel["roster"], trials=panel["triggers"][str(q)])
        for variant in ("echo", "withheld"):
            obs = {}
            raw, _ = PARENT["histories"](prep, ref, variant, 22, scan=obs)
            if variant == "echo":
                report[q] = obs
            else:
                assert report[q] == obs
            for order, an in PARENT["graduated"](raw, repeating=True):
                tagged = {}
                for n, (g, t) in an.items():
                    if isinstance(g[0], bool):
                        g = (*g, q)
                    tagged[n] = g, t
                allrows.append((order, tagged))
    return allrows, report


def certify(rows, reports):
    # The incoming order at Y is consistent across source changes. Retaining or
    # withdrawing the much later pulse leaves the science observation identical.
    for trigger, observations in reports.items():
        for (guide, occupied), (
            inside,
            marks,
            issue_count,
            payload_changes,
        ) in observations.items():
            assert not payload_changes
            assert inside in ([788054], [788054, 788060])
            if (guide, occupied) == ("ring", "0"):
                assert inside == ([788054] if trigger == 11 else [788054, 788060])
                assert [i for i, v in marks] == ([] if trigger == 11 else [trigger + 4])
                assert issue_count == [2, 2, 1, 1, 1, 0, 0, 0, None][trigger - 3]

    # Put both high- and low-ratio interpretations through one set of actual
    # clock phases per preparation, also shared by the nine releases.
    joined = []
    bounds = {}
    at_least = PARENT["BASE"]["at_least"]
    for ratio in (1, 1024):
        model = []
        for order, anchors in rows:
            fixed = {
                node: ((ratio, *clock), date)
                if isinstance(clock[0], bool)
                else (clock, date)
                for node, (clock, date) in anchors.items()
            }
            model.append((order, fixed))
        for pair, value in SOLVE["constraints"](model, F(1, 65536)).items():
            at_least(bounds, pair, value)
        for trigger in range(3, 12):
            for occupied in (True, False):
                for name, duration in (
                    ("P", F(1, 2)),
                    ("Y", F(1, 4) if occupied else F(1, 4 * ratio)),
                ):
                    start = (ratio, occupied, name, trigger)
                    stop = (ratio, occupied, "O", trigger)
                    at_least(bounds, (start, stop), duration)
                    at_least(bounds, (stop, start), -duration)
        joined.extend(model)
    PARENT["verify_dates"](joined, bounds)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    reference = load(HERE.parents[1] / "books.json.gz")
    for width, panel in load(HERE / "books.json.gz").items():
        rows, reports = read(panel, reference[width])
        certify(rows, reports)
        print(
            f"{width}: nine launches and eight O phases; the same clock profiles admit 1 and 1,024."
        )
