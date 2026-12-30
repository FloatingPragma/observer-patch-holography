"""Register two local bits without changing any payments or their order."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "service.py"))
A = S["A"]


def acquire(width):
    phase = S["S"]["read"]["load"](HERE.parents[1] / "phase.json.gz")
    result = {}
    for sense in (1, -1):
        for key, bank, loc, _, _ in A["openings"](width, sense):
            name = f"{sense}/{key}"
            path = S["S"]["read"]["free_path"](phase[name]["bare"], 1950)
            if path[-1] != 1950:
                continue
            panel = {}
            for ink in range(4):
                base, pilots = S["arrange"](bank, loc, path, "normal", ink)
                panel[str(ink)] = S["expose"](base, loc, pilots, 2, {})
                if ink == 3:
                    panel["quiet"] = S["expose"](base, loc, pilots, 2, {}, live=False)
            result[name] = panel
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for initial acquisition.")
    data = acquire(3)
    assert data == acquire(4)
    A["archive"]("labels", data, HERE)
