"""Announce the asymmetric-release decision before acquiring its sales."""

from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
MIX = {"west": (256, 128), "east": (128, 256)}
MASKS = {"west": (9,), "east": (21,), "both": (9, 21), "neither": ()}


def predict(guide, level):
    old = R["load"](guide / f"level{level}.json.gz")
    target = [old["sides"][i][0] for i in (10, 20)]
    out = {}
    for drive, (a, b) in MIX.items():
        for mask, occupied in MASKS.items():
            solo = [R["forecasts"](old, occupied, v, {9: a, 21: b}) for v in target]
            pair = list(map(min, zip(*solo)))
            out[drive + "/" + mask] = {"solo": solo, "pair": pair}
        weak = "east" if drive == "west" else "west"
        pairs = {k: out[drive + "/" + k]["pair"] for k in MASKS}
        assert (
            pairs[weak][0] > pairs[drive][1] and pairs["both"][0] > pairs["neither"][1]
        )
    return out


if __name__ == "__main__":
    guide = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent
    for level in (3, 202):
        print(level, json.dumps(predict(guide, level), sort_keys=True))
