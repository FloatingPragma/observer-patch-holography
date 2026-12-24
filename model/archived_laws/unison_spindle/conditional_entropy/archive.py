"""Reread both full deliveries, count each pair once and keep every history."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import clock_trial
from ..causal_clock import records
from ..diamond import history
from ..regular_ball import drive
from ..wall_balance import power
from ..wall_clock import replication
from . import generate, pair

THRESHOLD = np.log(200 * 4 / 0.01)


def jobs(root, extra):
    for panel, pin in power.PINS.items():
        base = (
            power.HERE / "fresh" / "spindle"
            if panel == "fresh"
            else power.radius.HERE / panel
        )
        for key, row in power.manifest(base, pin).items():
            yield ("original", key, base, row)
    for key, row in power.manifest(drive.HERE / "sample", drive.SAMPLE).items():
        yield ("original", key, drive.HERE / "sample", row)
    for j, sub in enumerate(("", "clock_replica")):
        base = clock_trial.ROOTS["spindle"] / sub
        for key, row in power.manifest(base, records.PINS["spindle"][j]).items():
            if key.startswith("L2-"):
                yield ("clock", key, base, row)
    for args in replication.tasks(root):
        yield (args[0].name, args[1], None, args)
    for key, row in power.manifest(extra, history.PIN).items():
        yield ("extra", key, extra, row)


def read(job):
    panel, key, base, row = job
    if base is None:
        k, pins, info, tape, signs, _ = replication.deliveries(row)
        if k != key:
            raise ValueError("archive order")
        signs = signs[:, :, 0]
    else:
        pins = None
        info, tape, signs = clock_trial.read(base, key, row)
    pred = pair.predict(info, tape)
    out = pair.score(pred, signs, 0)
    return panel, key, pins, out


def pool(rows):
    return {
        k: (max if k in ("check", "peak") else sum)(r[k] for r in rows) for k in rows[0]
    }


def run(root, extra, workers):
    cases = {}
    pins = {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for panel, key, entry, score in executor.map(read, jobs(root, extra)):
            if entry is not None:
                pins[key] = (entry, None)
            if key in cases:
                raise ValueError("repeated history")
            print(panel, key, score["encounters"], score["log_e"], flush=True)
            cases[key] = dict(panel=panel, scores=score)
    replication.combine(pins, lambda z: len(z))
    ref = json.loads((history.r.HERE / "history.json").read_bytes())["cases"]
    if cases.keys() != ref.keys() or len(cases) != 168:
        raise ValueError("wrong history set")
    groups = {
        k: pool([r["scores"] for r in cases.values() if r["panel"] == k])
        for k in ("original", "clock", "validation", "receivers", "extra")
    }
    return dict(critical=THRESHOLD, groups=groups, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("extra", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    report = run(args.root, args.extra, args.workers)
    (generate.HERE / "archive.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
