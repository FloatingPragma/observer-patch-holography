"""Verify one continuing pair of causal enclosures from its bilateral tickets."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
echo = run_path(str(HERE / "read.py"))
books = echo["books"]


def check():
    rows = json.loads(gzip.decompress((HERE / "crossed.json.gz").read_bytes()))
    roots = books["load"](HERE.parents[2] / "reports.json.gz")
    result = {}
    for key, sites, _, _, _, opened, old in echo["source"]["cases"]():
        seed, mask, arm = key.split("/")
        if seed != "1500" or arm not in ("baseline", "annulus"):
            continue
        marked = books["after_source"](opened, books["book"](old["early"]))
        start = books["after_source"](
            marked, books["book"](roots[key]["before"]["words"])
        )
        for y in (4, 91, 207):
            variants = rows[f"{arm}/{mask}"][str(y)]
            pair = {}
            end = {}
            for mode in ("held", "late"):
                state = start
                scans = []
                assert len(variants[mode]) == 2
                for rev, raw in enumerate(variants[mode]):
                    path, tip, helper = echo["route"](sites, y, bool(rev))
                    ret = echo["record"](state, raw, path, tip, helper, mode, wait=8)
                    scans.append(ret)
                    state = books["after_source"](state, books["book"](raw))
                # When the second challenge starts, the previous turnaround
                # has already issued its response and the new turnaround has
                # registered the first answer. Compare each home's own clock.
                s0, a0, b0, f0 = scans[0]["credits"]
                s1, a1, b1, f1 = scans[1]["credits"]
                assert b0 <= s1 and f0 <= a1
                pair[mode] = scans
                end[mode] = state
            assert end["held"] == end["late"]
            for before, after in zip(pair["held"], pair["late"], strict=True):
                assert before["pilotWords"] == after["pilotWords"]
                assert before["tickets"] == after["tickets"]
                assert before["inward"] == after["inward"]
            g1, g2 = (row["inward"] for row in pair["held"])
            assert g2 == 1 and g1 in (1, 2)
            result[f"{arm}/{mask}/{y}"] = {
                "held": [r["credits"] for r in pair["held"]],
                "late": [r["credits"] for r in pair["late"]],
                "receiptGaps": [g1, g2],
            }
    assert len(result) == 96
    pairs = Counter(tuple(row["receiptGaps"]) for row in result.values())
    return {
        "cases": result,
        "pairCounts": {f"{a}/{b}": v for (a, b), v in sorted(pairs.items())},
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    x = check()
    data = json.dumps(x, sort_keys=True, indent=2) + "\n"
    path = HERE / "crossed-readings.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print(x["pairCounts"], "across 96 continuing comparisons with late controls")
