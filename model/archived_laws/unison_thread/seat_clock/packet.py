"""Delivered clock reports, after checking the complete ordinary settlements."""

from pathlib import Path
import json
import sys

import numpy as np

from .. import law, window
from ..seat_stress import settle
from ..seat_wave import settle as s

HERE = Path(__file__).parent
CASES = {
    "1963001": (s.THREE, s.larger_pin, "larger", 65),
    "1973001": (s.HOLD, s.stay_pin, "repeat_launch", 63),
}


def replay(key):
    path, pin, source, count = CASES[key]
    manifest = json.loads(path.read_bytes())
    (receipt,) = manifest.pop("cases").items()
    if pin() != manifest or receipt[0] != key:
        raise ValueError("wrong source")
    limit = json.loads((s.HERE / (source + ".json")).read_bytes())[key]["labels"]
    if count != limit:
        raise ValueError("different movement window")
    sample = law.simulate(3, int(key), late=True)
    _, checked = settle.packet(sample)
    if receipt[1] != checked:
        raise ValueError("changed full replay")
    info, tape, signs, seal = law.deliver(*sample, 0)
    if "seed" in info or seal != checked["seals"][0]:
        raise ValueError("invalid delivery")
    head, view = window.through(info, tape, limit)
    return dict(
        head=np.array(json.dumps(head, sort_keys=True)), **view, sign=signs[:limit]
    )


def extract(root):
    root.mkdir(exist_ok=True, parents=True)
    for key in CASES:
        data = replay(key)
        dest = root / ("L3-" + key + ".npz")
        np.savez_compressed(dest, **data)
        print(key, data["sign"].shape, s.s.digest(dest), flush=True)


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
