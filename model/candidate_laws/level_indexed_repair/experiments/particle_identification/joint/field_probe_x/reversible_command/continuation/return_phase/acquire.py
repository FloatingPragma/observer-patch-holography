"""Serial Z exposures on the calibrated and unaltered mounted flight cuts."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CAL = run_path(str(HERE.parent / "acquire.py"))
RIG = CAL["RIG"]
LAB = RIG["LAB"]
S = run_path(str(HERE.parent / "sector.py"))
N, W, P, Z = CAL["CREW"]
EXPOSE = CAL["exposure"]


def copy(original):
    return LAB["Lab"](
        LAB["clone"](original.b, original.ids, space=128, roster=RIG["ROSTER"]),
        original.ids,
    )


def library():
    programs = {S["ZERO"]: ""}
    todo = deque(programs)
    while todo:
        previous = todo.popleft()
        for letter in "NWPZ":
            state = S["step"](previous, letter)[0]
            if state not in programs:
                programs[state] = programs[previous] + letter
                todo.append(state)
    assert len(programs) == 54
    return sorted(
        set(programs.values()) | {"N", "Z", "WP", "NN", "W", "P", "WPZZ", "NNZZ"}
    )


def drive(lab):
    return [EXPOSE(lab, funds=[Z]) for _ in range(36)]


def campaign(label):
    width, sense = map(int, label.split("/"))
    _, (cut,) = RIG["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
    base, prep = RIG["commissioned"](cut, N)
    ordinary = {}
    for load in library():
        lab = copy(base)
        setup = [EXPOSE(lab, funds=[CAL["SITE"][v]]) for v in load]
        ordinary[load] = dict(setup=setup, drive=drive(lab))
    routes = {}
    for branch in "WPZ":
        _, (cut,) = RIG["FORK"]["catch"](
            width, sense, CAL["SITE"][branch], True, stop_numbers=(6,)
        )
        routes[branch] = {}
        for arm in ("intact", "withdrawn"):
            lab = copy(cut)
            if arm == "withdrawn":
                lab.park(W)
            else:
                for src in (W, N, CAL["SITE"][branch]):
                    lab.command([lab.ids[src]])
            routes[branch][arm] = drive(lab)
    return dict(preparation=prep, ordinary=ordinary, routes=routes)


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = {}
    for key in ("5/1", "6/-1"):
        result[key] = campaign(key)
        print(
            key,
            len(result[key]["ordinary"]),
            "aligned exposures and six original cuts",
            flush=True,
        )
    payload = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload


if __name__ == "__main__":
    main()
