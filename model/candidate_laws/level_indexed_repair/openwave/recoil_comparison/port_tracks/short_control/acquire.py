"""Measure the two registered routes on complete Level 4 and test the common catcher."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
native = runpy.run_path(str(HERE.parent / "acquire.py"))
GUIDES = {"A": [4129, 4134, 4133, 4156, 4147], "B": [4156, 4159, 4156, 4147]}
WITNESS = 4684


def collect():
    output = {}
    for order in ("standard", "reversed"):
        opening = native["prepare"](
            4, seed=6275, placement=1, stock=1, reverse_priority=order == "reversed"
        )
        assert opening.active.sum() == 10200 and opening.mask[4156] == 0
        doors = list(opening.near[4156])
        assert (doors.index(4159) + 1) % 3 == doors.index(4147)
        roster, trials = {}, {}
        for marked in (False, True):
            mask = opening.mask.copy()
            if marked:
                mask[4156] |= 2
            bank = replace(opening, mask=mask)
            for guide, path in GUIDES.items():
                trials[f"{guide}/{int(marked)}"] = native["exposure"](
                    bank, path, WITNESS, "science", roster
                )
            if marked:
                for mode in ("direct", "dark"):
                    trials[mode] = native["exposure"](
                        bank, GUIDES["B"], WITNESS, mode, roster
                    )
        output[order] = dict(trials=trials, roster=roster)
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = json.dumps(collect(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("12 native source windows with 24 post-capture tests.")
