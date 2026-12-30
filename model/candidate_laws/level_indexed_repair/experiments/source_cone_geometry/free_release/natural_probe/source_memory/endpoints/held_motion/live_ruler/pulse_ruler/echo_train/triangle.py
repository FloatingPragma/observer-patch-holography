"""Use the same clock preparation for all three bidirectional comparisons."""

import argparse
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE / "acquire.py"))
FORK = run_path(str(HERE.parent / "fork.py"))


def triangle(bank, chart, homes):
    # Enroll a single set of homes, paths and pilots before choosing a pair.
    routes = [TRAIN["route"](chart, a, b) for a, b in combinations(homes, 2)]
    watched = {v for h in homes for v in chart[h][1] if v in chart}
    supply = {u: 510 for u in watched.union(*routes)}
    return [
        TRAIN["expose"](bank, chart, path, mode, common_funding=supply)
        for route in routes
        for path in (route, route[::-1])
        for mode in ("on", "wait", "break")
    ]


def acquire(level):
    if level == 202:

        def survey(bank, chart, homes):
            y, f, o, _ = homes
            return triangle(bank, chart, (f, y, o))

        return FORK["acquire"](14, survey)
    clock = TRAIN["CLOCK"]
    chart, _, _, states = clock["specimens"](2)
    return {
        name: triangle(states[name][2], chart, (276, 283, 440))
        for name in ("blank", "direct")
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level", type=int, choices=(2, 202))
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    TRAIN["CLOCK"]["LAB"]["archive"](
        HERE / f"triangle-{opts.level}.json.gz", acquire(opts.level), opts.record
    )
    print("Compared three paid clocks on Level", opts.level)
