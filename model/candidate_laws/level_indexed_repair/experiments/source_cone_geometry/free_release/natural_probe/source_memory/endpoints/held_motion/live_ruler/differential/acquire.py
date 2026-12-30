"""Buy ranges to all sites seen on either flight, starting at its original launch."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE.parent / "acquire.py"))
CLOCK = run_path(str(HERE.parents[2] / "clock_response" / "acquire.py"))
N = LIVE["N"]


def acquire():
    chart, panel, _, arms = CLOCK["specimens"](2)
    target = panel[2]
    archived = LIVE["load"](HERE.parents[2] / "held_motion" / "books.json.gz")["2"]
    histories = {"268/0": "blank", "268/1": "268/1", "26/1": "26/1"}
    result = {}
    for q in (258, 440):
        trajectories = {}
        for key in histories:
            words = archived["records"][key][str(q)]["words"]
            path, _ = LIVE["R"]["flight"](words, q, chart, arms["blank"][2].a.sink)
            trajectories[key] = [q, path[0][2], path[1][2]]
        sites = sorted({target, *(p for path in trajectories.values() for p in path)})
        watched = set(sites) | {v for h in sites for v in chart[h][0] if v in chart}
        for key, preparation in histories.items():
            bank = arms[preparation][2]
            trial = N["reserve"](bank, {q: 1})
            N["advance_reserved"](trial, {q: 1}, limit=0)
            books = LIVE["survey"](trial, sites, watched)
            for h in sites:
                child = LIVE["purchase"](trial, {h: 384})
                books[f"{h}/384"] = LIVE["pages"](trial, child, watched)
            result[f"{key}/{q}"] = {"sites": sites, "books": books}
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a new archive.")
    CLOCK["LAB"]["archive"](HERE / "survey.json.gz", acquire(), bool(sys.argv[1:]))
