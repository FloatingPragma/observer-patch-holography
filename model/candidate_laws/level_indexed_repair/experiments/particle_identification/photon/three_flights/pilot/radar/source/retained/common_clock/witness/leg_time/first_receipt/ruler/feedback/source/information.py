"""How well can the local bid and the distant journal identify the initial deposit?"""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def partition(observations):
    classes = {}
    for name, reading in observations.items():
        classes.setdefault(reading, set()).add(name)
    return {frozenset(group) for group in classes.values()}


def main():
    trials = R["load"](HERE / "source.json.gz")
    named = ("vacant", "sham", "occupied")
    blind = {frozenset(named)}
    resolves = {frozenset(named[:2]), frozenset(named[2:])}
    for crossed in (0, 1):
        trials_here = {name: trials[f"{crossed}/{name}"] for name in named}
        outer = partition({name: v["pages"]["1950"] for name, v in trials_here.items()})
        before, after = [
            partition(
                {name: R["bid"](v["bids"][cut]) for name, v in trials_here.items()}
            )
            for cut in ("opening", "mark")
        ]
        assert before == resolves
        assert (after, outer) == ((blind, resolves) if crossed else (resolves, blind))
        print(
            "Guide crosses source:",
            bool(crossed),
            "bits about equiprobable occupied/vacant source at late local bid and in 1950's book:",
            int(after == resolves),
            int(outer == resolves),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
