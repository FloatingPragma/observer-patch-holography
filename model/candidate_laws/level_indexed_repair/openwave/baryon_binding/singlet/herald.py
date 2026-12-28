"""Read observer 13 first, then open all four local choices on the continuing bank."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "acquire.py"))


def acquire(reverse):
    blank, groups, doors, priority = LAB["prepare_blank"](reverse)
    cases = {}
    for z, k in product(LAB["PERMS"], range(3)):
        f = tuple((k - i) % 3 for i in z)
        bank = LAB["enroll"](blank, groups, z, f, reverse)
        after, first = LAB["scan"](bank, groups, (0, 0, 0), reverse, (2,))
        choices = {}
        for a, b in product(range(2), repeat=2):
            _, window = LAB["scan"](after, groups, (a, b, 0), reverse, (0, 1))
            choices[f"{a}{b}"] = window
        cases[f"{LAB['key'](z)}/{k}"] = {
            "prep": LAB["SERVICE"]["records"](bank, LAB["cut"](blank)),
            "first": first,
            "choices": choices,
        }
    return dict(
        doors=doors,
        priority=priority,
        emitters=groups,
        receivers=LAB["OBS"],
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    panels = {k: acquire(k == "reversed") for k in ("ordinary", "reversed")}
    raw = json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "herald.json.gz"
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 36 prior heralds and all 144 continuing setting branches.")
