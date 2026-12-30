"""Predict the next two complete free passages from the enrolled Level 202 opening."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
PROFILE = HERE.parents[1] / "source_meter" / "source_profile"
F = run_path(str(PROFILE / "forecast.py"))
LOADS = ((5,6,1), (5,7,0))


def arrivals(walk, home):
    return [i for i, site in enumerate(walk[1:], 1) if site == home]


def make():
    stock, phase, roster, sink, _ = F["PRIOR"]["input_opening"]()
    fly = F["PRIOR"]["BASE"]["BASE"]["local_route"]
    results = []
    for amounts in LOADS:
        _, remaining, doors = F["settle"]((*amounts,0), stock, phase, roster, sink)
        walk = fly(7, roster, sink, remaining, doors)
        results.append({"amounts": amounts, "walk": walk,
                        "receiver0": arrivals(walk,0), "receiver16": arrivals(walk,16)})
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the advance forecast.")
    raw = json.dumps(make(), separators=(",",":"))+"\n"
    book = HERE/"forecast.json"
    if sys.argv[1:]:
        with book.open("x") as output:
            output.write(raw)
    assert book.read_text() == raw
    for row in json.loads(raw):
        print(row["amounts"], row["receiver0"], row["receiver16"])
