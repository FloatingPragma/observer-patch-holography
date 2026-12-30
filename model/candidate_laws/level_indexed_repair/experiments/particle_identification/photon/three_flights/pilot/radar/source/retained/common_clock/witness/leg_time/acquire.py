"""Buy the one-link ruler on the preparations used for the local timing standard."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parents[1] / "survey.py"))
A = S["A"]
PAIR = (1950, 1947)


def buy(base, loc, u):
    grant = {} if u is None else {loc[u]: 96}
    child = A["reserve"](base, grant)
    A["advance"](child, grant)
    assert child.settled and child.stock[child.a.sink] == base.stock[base.a.sink]
    return A["TURN"]["increments"](A["pages"](base, loc), A["pages"](child, loc))


def held(width):
    phase = S["read"]["load"](HERE.parent / "phase.json.gz")
    result = {}
    for key, bank, loc, _, _ in A["openings"](width, -1):
        bare = phase["-1/" + key]["bare"]
        assert A["pulse"](bank, loc, 0, True) == bare
        path = S["read"]["free_path"](bare, 1950)
        if path[-1] == 1950:
            result[key] = {str(u): buy(bank, loc, u) for u in sorted(set(path))}
    return result


def acquire(width):
    original = S["read"]["load"](HERE.parents[1] / "aperture.json.gz")
    result = {}
    for key, bank, loc, _, watched in A["openings"](width):
        base = A["TURN"]["discharge"](bank, loc, 1947)
        assert A["pulse"](base, loc, 2, True) == original[key]["local"]
        pair, unrestricted = {}, {}
        for u in [None, *PAIR]:
            pages = S["survey"](base, PAIR, watched, loc, u, 96)
            pair[str(u)] = {str(h): tape for h, tape in pages.items() if tape}
            unrestricted[str(u)] = buy(base, loc, u)
        result[key] = dict(pair=pair, unrestricted=unrestricted)
    return result


if __name__ == "__main__":
    comparison = "--held" in sys.argv
    if comparison:
        sys.argv.remove("--held")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    operation = held if comparison else acquire
    data = operation(12)
    assert data == operation(13)
    A["archive"]("held" if comparison else "bond", data, HERE)
