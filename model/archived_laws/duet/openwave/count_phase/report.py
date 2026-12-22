"""Run analysis on the four archived payloads. Nothing is written by default."""

import json
import numpy as np
from . import follow, infer, meetings, profile, records, stationary


def collect():
    x = records.panel()
    primary = infer.run(x)
    checks = {}
    for name, panel in (("train", x[np.arange(len(x)) // 2 % 4 != 3]), ("full", x)):
        params = np.array(primary[name]["rates"])
        checks[name] = {
            a: profile.enclose(panel, params, a, b)
            for a, b in primary[name]["fits"].items()
        }
    reference = records.reference()
    another, matched = meetings.compare()
    scale = reference["scale"]
    ratio = primary["full"]["fits"]["ready"]["angle"] / scale
    split = primary["full"]["split"] / scale
    return dict(
        primary=primary,
        checks=checks,
        reference=reference,
        free=another,
        meetings=matched,
        phase_per_price=ratio,
        split_per_price=split,
        fixed=[profile.by_price(x, ref["scale"]) for ref in (reference, another)],
        recognition=follow.secondary(x, primary),
        post=follow.diagnostic(),
        unguided=follow.unguided(),
        limits=follow.limits(),
        settled=stationary.rates(5),
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2, allow_nan=False))
