"""Optional comparison to the original four receivers for every displayed bound."""

import json
import sys
from pathlib import Path

import numpy as np

from . import read


def verify(root):
    keys, tape, *_ = read.pair.load()
    res = json.loads((read.HERE / "results.json").read_bytes())
    tags = {res["case"]["tag"]}
    for r in res["collisions"].values():
        tags.update(tag for tag, _ in r.get("rows", []))
    pairs = set()
    for tag in tags:
        seed, q, h, arms, remote = tag.split(":")
        sec = next(k.split(":")[0] for k in keys if k.endswith(f":{seed}:{q}:0"))
        for loc in range(8):
            bits = int(remote) * 8 + loc if h == "47" else 8 * loc + int(remote)
            for arm in arms.split("-"):
                name = f"{seed}_{q}_{arm}_{bits:02}"
                i = keys.index(f"{sec}:{seed}:{q}:{bits}") * 4 + read.ARMS.index(arm)
                pairs.add((sec, name, i))
    cases = {}
    for sec in ("all", "reverse"):
        cases[sec], digest = read.pair.export.pinned(sec)
        if read.pair.settle.digest(root / sec / "manifest.json") != digest:
            raise ValueError("changed manifest")
    for sec, name, i in sorted(pairs):
        sample = read.pair.export.pull((root / sec / name, cases[sec][name]))
        for col in sample:
            np.testing.assert_array_equal(sample[col], tape[col][i])
    return dict(
        settings=len(tags),
        settlements=len(pairs),
        receivers=list(read.pair.settle.RECEIVERS),
    )


if __name__ == "__main__":
    print(verify(Path(sys.argv[1])))
