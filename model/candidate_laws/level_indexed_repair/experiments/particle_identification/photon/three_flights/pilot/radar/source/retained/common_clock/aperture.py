"""Test a one-link return and a narrower purchase on identical dated flights."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "survey.py"))
A = S["A"]


def acquire(width):
    books = S["read"]["load"](HERE / "clocks.json.gz")
    measurements = {}
    for key, bank, loc, _, watched in A["openings"](width):
        path = S["read"]["free_path"](books[key]["shots"]["0"], 1950)
        before = A["pages"](bank, loc)
        short = A["TURN"]["discharge"](bank, loc, 1947)
        data = {
            "command": A["TURN"]["increments"](before, A["pages"](short, loc)),
            "local": A["pulse"](short, loc, 2, True),
            "off": A["pulse"](short, loc, 2, False),
        }
        if path[-1] == 1950:
            working = sorted(set(path))
            columns = {}
            for u in [None, *working]:
                pages = S["survey"](bank, working, watched, loc, u, 384)
                columns[f"384/{u}"] = {str(h): v for h, v in pages.items() if v}
            data["route"] = columns
        measurements[key] = data
    return measurements


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    local = acquire(2)
    assert local == acquire(3)
    A["archive"]("aperture", local)
