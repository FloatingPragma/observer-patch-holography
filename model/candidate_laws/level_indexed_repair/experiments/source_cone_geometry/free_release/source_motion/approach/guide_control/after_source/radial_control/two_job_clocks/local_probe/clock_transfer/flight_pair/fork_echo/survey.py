"""Purchase all three fork baselines precisely at O's accepted mirror reply."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
INSTRUMENT = run_path(str(HERE / "acquire.py"))
FLIGHT = INSTRUMENT["FLIGHT"]


def acquire(width, dose, gate):
    def at_return(run, paths, landmarks, loc, reg, words, clock, stage):
        from continuation import advance_reserved, reserve

        centre, _, y, f, o = landmarks
        homes = [y, f, o]
        watched = sorted(set(homes).union(*(reg(h)["doors"] for h in homes)))
        background = [loc(h) for h in paths if h != 15]
        if not int(stage.stock[loc(centre)]):
            background.append(loc(centre))

        def buy(h):
            grants = background + ([] if h is None else [loc(h)] * dose)
            copy = reserve(run, grants)
            advance_reserved(copy, grants)
            assert copy.settled and copy.remaining == run.remaining
            return {
                str(j): copy.words(loc(j))[sum(clock(run, j)) :].tobytes().hex()
                for j in watched
            }

        return dict(
            local={str(h): [int(run.hand[loc(h)]), *clock(run, h)] for h in watched},
            members=homes,
            zero=buy(None),
            columns={str(h): buy(h) for h in homes},
            cut={str(h): [clock(run, h)[0], clock(run, h)[1]] for h in (y, f, o)},
        )

    trials = INSTRUMENT["capture"](width, "both", gate, on_return=at_return)
    return {
        f"{g}/{occ}/{tag}": row["survey"]
        for g, study in trials.items()
        for occ, case in study.items()
        for tag, row in case["runs"].items()
    }


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--held", "--wide", "--early"}:
        raise SystemExit(
            "Use --held for 192 grants, --wide for width 18, and --early for the first echo."
        )
    width = 18 if "--wide" in args else 14
    dose = 192 if "--held" in args else 96
    gate = 1 if "--early" in args else 39
    path = HERE / (
        f"early-{width}-{dose}.json.gz"
        if gate == 1
        else f"ranges-{width}-{dose}.json.gz"
    )
    raw = json.dumps(
        acquire(width, dose, gate), sort_keys=True, separators=(",", ":")
    ).encode()
    if "--record" in args:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(width, dose, gate, "three independent purchases reproduced at each return")
