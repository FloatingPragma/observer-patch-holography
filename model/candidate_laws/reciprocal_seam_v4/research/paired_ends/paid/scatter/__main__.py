"""Independent neutral recoil and work-meter comparisons on both signs."""

import argparse
import json

import numpy as np

from .. import read
from ..packet import __main__ as delivery
from . import collision as c, counts, score, terminal

SEED = 4077605825


def replay():
    rng = np.random.default_rng(SEED)
    extra = np.random.default_rng(SEED+1)
    bills, _ = delivery.replay(1.)
    comparisons = {(row["n"], row["side"], row["law"]): row for row in bills}
    summary, raw = [], []
    for n in (8, 10):
        for control in c.CONTROLS:
            for side in (1, -1):
                label = dict(n=n, control=control, side=side)
                data = counts.draw(rng, n, control)
                data["terminal"] = terminal.terminal(extra, n, side, control)
                raw.append(dict(**label, records=data))
                try:
                    result = score.infer(data)
                except read.Unresolved as exc:
                    summary.append(dict(**label, unresolved=str(exc)))
                    continue
                other = comparisons[n, side, "ordinary" if control == "reduced" else control]
                price, speed = other["work"], other["speed"]
                signs = terminal.identify(data["terminal"], data["rows"][2], data["electric"])
                summary.append(dict(**label, **result, terminal=signs, work=price, ruler=speed,
                                    speed_agrees=read.intersects(result["speed"], speed),
                                    work_agrees=price is not None
                                    and read.intersects(result["price"], price)))
    return summary, raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    reports, records = replay()
    print(json.dumps(dict(summary=reports, records=records) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
