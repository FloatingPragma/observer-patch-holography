"""Full turns, competing substitutions and two held work tests near both catches."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
read, load, donors = (BASE[k] for k in ("read", "load", "DONORS"))


def verify():
    ref = load(HERE.parents[1] / "charge/books.json.gz")["rosters"][0]
    originals = load(HERE / "reset.json.gz")
    standards = load(HERE / "standard.json.gz")
    follow = load(HERE / "follow.json.gz")
    assert len(originals) == 2
    for rev, (orig, stand, d) in enumerate(
        zip(originals, standards, follow, strict=True)
    ):
        case = orig["tests"]["flight"]["AB"]
        assert case["capture"] == d["capture"] == stand["capture"]
        assert stand["roster"].items() <= d["roster"].items()
        roster = {int(k): v for k, v in d["roster"].items()}
        for u, (peers, priority) in roster.items():
            assert peers == ref[str(u)][0] and priority == sorted(
                peers, reverse=not rev
            )
        initial = {int(k): tuple(v) for k, v in case["first"].items()}
        state = read(roster, initial, list(donors.values()), case["capture"])
        assert d["tests"].keys() == stand["tests"].keys() == case["first"].keys()
        missed = []
        for k, (fill, arms) in d["tests"].items():
            u = int(k)
            assert stand["tests"][k] == [fill, [arm[:2] for arm in arms]]
            start = read(roster, state, [] if state[u][0] else [u], fill)
            assert start[u][0] == 1
            a, b, c = roster[u][0]
            responses = []
            for grants, (book, one, two) in zip(
                ([u] * 3, [a, b, c], [b, b, c]), arms, strict=True
            ):
                end = read(roster, start, grants, book)
                read(roster, end, [u], one)
                read(roster, end, [a], two)
                responses.append(({i: end.get(i, (0, 0)) for i in roster}, one, two))
            trial, equivalent, wrong = responses
            assert trial == equivalent and trial[0] != wrong[0]
            assert trial[1:] != wrong[1:]
            if trial[1] == wrong[1]:
                missed.append(u)
        assert len(d["tests"]) == 17 and missed == [32674325]
        print(
            "Priority",
            rev,
            "17 equal substitutions, 16 wrong routes detected at source, 17 with neighbour.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
