"""Report the inversion and controls, with --raw for the full marginal tables."""

import argparse
import json

import numpy as np

from ..two_lane import counts
from . import current, impulse, path, portal, resolve, sight, stores, windows


def replay():
    filled = portal.background()
    app = portal.Receiver(filled)
    raw = dict(local=portal.clocks(app, np.random.default_rng(1811)))
    calibration = {}
    local = []
    for item in raw["local"]:
        lines = resolve.solve(item["hits"])
        gain = counts.scales(**item["calibration"])["gain"]
        calibration[item["bank"], item["line"]] = lines[0], gain
        local.append(dict(bank=item["bank"], line=item["line"], intervals=lines))
    report = dict(local=local, windows=[windows.measure(x["hits"]) for x in raw["local"]])
    rng = np.random.default_rng(1823)
    for name in ("original_steps", "altered_steps"):
        detector = app if name == "original_steps" else portal.Receiver(filled, changed=True)
        raw[name] = sight.sample(detector, rng)
        report[name] = sight.check(raw[name], calibration)
    raw["directed"] = current.sample(filled, np.random.default_rng(1801))
    report["directed"] = [
        dict(**current.read(row), **current.diagnostic(filled, row["bank"], row["line"]))
        for row in raw["directed"]]
    report["supply"] = dict(matched=path.attempt(0, 0), forward=path.attempt(0, 0, adjoint=False),
                            unfiltered=path.attempt(0, 0, filter_contact=False)[0])
    raw["stores"] = stores.sample(filled, np.random.default_rng(1847))
    report["stores"] = stores.report(raw["stores"])
    raw["pushes"] = impulse.sample(filled, np.random.default_rng(1877))
    report["pushes"] = [impulse.read(case) for case in raw["pushes"]]
    return report, raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    summary, raw = replay()
    print(json.dumps(dict(summary=summary, records=raw) if args.raw else summary, indent=2))
