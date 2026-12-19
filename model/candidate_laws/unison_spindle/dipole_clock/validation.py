"""Repeat the intervals with no opening selection. Also drop every drift equation."""

import json
import numpy as np
from scipy.stats import norm

from . import split, radius
from .read import HERE
from .. import field_transfer as transfer

PIN = "19ed888a71445490fbfa99322134977c1485b6865fccc842b15c760e3f41f951"
CUT = float(norm.isf(0.01 / 144))
GROUPS = {"first": range(3), "second": range(3, 8), **split.GROUPS}


def run():
    cases = {}
    for key, info, tape, seal in radius.receipts("check", PIN):
        inst, source, error = transfer.prepare(info, tape["lo"][0] - tape["hi"][0])
        y = transfer.projected(tape, inst)
        row = cases[key] = dict(writes=info["passes"], numerical=error, coverage=seal)
        for name in ("fixed", "free"):
            row[name] = split.compare(inst, source, y, GROUPS, CUT, name == "free")
        print(key, info["passes"], flush=True)
    pool = {}
    for name in ("fixed", "free"):
        pool[name] = {}
        for group in GROUPS:
            group_cases = [r[name][group] for r in cases.values()]
            c = np.sum([r["coefficients"] for r in group_cases], axis=0)
            pool[name][group] = split.interval(c, group_cases[0]["reference"], CUT)
    return dict(manifest=PIN, cut=CUT, cases=cases, pool=pool)


if __name__ == "__main__":
    data = run()
    (HERE / "validation.json").write_text(
        json.dumps(data, allow_nan=False, indent=2) + "\n"
    )
    for tag, grp in data["pool"].items():
        print(tag, {k: (r.get("left"), r.get("right"), r["z"]) for k, r in grp.items()})
