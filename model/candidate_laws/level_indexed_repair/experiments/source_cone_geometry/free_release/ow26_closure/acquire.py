"""Native single-unit release on unchanged and one-turned corner guides."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
PAIR = LAW / "experiments/particle_identification/families/pairs"
PLAN = "178121fec0ab86ff52670d3462cf7168786317049f48fc31b393edb017582a1d"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def books(frames):
    homes = sorted({h for frame in frames for h in frame}, key=int)
    return {h: "".join(frame.get(h, "") for frame in frames) for h in homes}


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable checks.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = load(PAIR / "flights.json.gz")
    lib = run_path(str(PAIR / "flights.py"))
    result = {}
    for v in range(12):
        for sense in (-1, 1):
            samples = []
            for width in (1, 2):
                base, loc, ring = lib["opening"](v, sense, width)
                path = [2 * ring[(j * sense) % 5] + (j % 2) for j in range(11)]
                home = path[4]
                prior, forward = path[3], path[5]
                hand = base.hand.copy()
                doors = lib["chart"](home)
                assert doors[int(hand[loc(home)])] == forward
                hand[loc(home)] = doors.index(prior)
                trials, rosters = {}, {}
                for name, case in (
                    ("reference", base),
                    ("turned", replace(base, hand=hand)),
                ):
                    for pulse in (False, True):
                        f = lib["record"](case, loc, [path[0]] if pulse else [])
                        if name == "reference" and pulse:
                            assert f == raw[str(v)]["trials"][f"{sense}/0"]
                        key = name + ("-blank" if not pulse else "")
                        trials[key] = books(f)
                        if not pulse:
                            assert not trials[key]
                        for h in trials[key]:
                            rosters[h] = lib["roster"](case, int(h))
                samples.append(dict(ring=list(ring), rosters=rosters, trials=trials))
            assert samples[0] == samples[1]
            result[f"{v}/{sense}"] = samples[0]
    out = json.dumps(
        dict(plan=PLAN, samples=result), sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(out, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == out
    print(
        "Verified 192 native ordinary clearings on two collars, including 96 blank runs."
    )


if __name__ == "__main__":
    main()
