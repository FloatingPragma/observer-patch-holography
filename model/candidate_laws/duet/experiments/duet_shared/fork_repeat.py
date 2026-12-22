"""Recheck the two largest native deviations. Predict returns from holds."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from math import hypot
from pathlib import Path

from . import (
    flight,
    fork_audit,
    fork_bounds,
    fork_clock,
    fork_native,
    fork_read,
    fork_trial,
)

STAGES = {"holds": (261180000, 3072), "repeat": (261190000, 4096)}
TARGETS = (("duet", "E"), ("duet_shared", "C"))


def designs(stage):
    seed, n = STAGES[stage]
    for law, code in TARGETS:
        for _ in range(n):
            yield law, code, -1, -1, seed
            seed += 1


def settings(base, stage):
    data = dict(
        fork_native.inputs(base),
        followup=fork_trial.digest(Path(__file__)),
        design=fork_trial.digest(base / "REPEAT.md"),
    )
    if stage == "repeat":
        data["holds"] = fork_trial.digest(base / "holds.json")
    return data


def produce(base, stage):
    folder = base / stage
    data = settings(base, stage)
    folder.mkdir()
    (folder / "inputs.json").write_bytes(flight.encode(data))
    for law, _ in TARGETS:
        (folder / law).mkdir()
    with ProcessPoolExecutor(max_workers=4) as pool:
        runs = list(
            pool.map(
                fork_native.release, ((folder, c) for c in designs(stage)), chunksize=12
            )
        )
    (folder / "manifest.json").write_bytes(flight.encode(dict(**data, runs=runs)))
    print(
        len(runs),
        "releases,",
        sum(r["free"] + r["booked"] for r in runs),
        "comparisons",
    )


def cases(folder):
    data = json.loads((folder / "manifest.json").read_bytes())
    rows = data.pop("runs")
    assert (
        data
        == settings(folder.parent, folder.name)
        == json.loads((folder / "inputs.json").read_bytes())
    )
    assert [
        (r["law"], r["code"], r["sign"], r["source"], r["seed"]) for r in rows
    ] == list(designs(folder.name))
    return rows


def idle(rows):
    # For a vacancy at 6 and a single at 0, choice 1 leaves 0 single.
    return sum(
        row[0] == "load"
        and row[3] == [0, 6]
        and row[2] == 1
        and row[6][0][2] == row[6][1][2] == "ready"
        for row in rows
    )


def hold_forecast(base):
    folder = base / "holds"
    counts = {law: [] for law, _ in TARGETS}
    for r in cases(folder):
        rows = fork_clock.packet(folder, r)
        counts[r["law"]].append(dict(n=idle(rows[r["booked"] : -1])))
    return dict(
        panels={law: fork_read.estimate(panel, "n") for law, panel in counts.items()},
        sha256=fork_trial.digest(folder / "manifest.json"),
    )


def assess(base):
    folder = base / "repeat"
    upper = json.loads((base / "forecast.json").read_bytes())["panels"]
    forecast = json.loads((base / "holds.json").read_bytes())
    assert forecast["sha256"] == fork_trial.digest(base / "holds/manifest.json")
    hits = {law: [] for law, _ in TARGETS}
    for r in cases(folder):
        last = fork_clock.packet(folder, r)[-1]
        hits[r["law"]].append(dict(hit=int(last[0] == "load" and 0 in last[3])))
    output = {}
    for law, code in TARGETS:
        point = upper[law]["groups"][code]["answers"]["-1"]["odds"]
        band = fork_bounds.returns(1 + int(point[1] > 0), int(point[2] > 0))
        n = len(hits[law])
        k = sum(r["hit"] for r in hits[law])
        m, se = fork_read.estimate(hits[law], "hit")
        prev, sd = forecast["panels"][law]
        output[law] = dict(
            counts=[k, n],
            rate=[m, se],
            residual=[m - prev, hypot(sd, se)],
            upper=fork_read.exact_tail(k, n, [point[0]] * 2),
            interval=fork_read.exact_tail(k, n, band),
        )
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "action", choices=("holds", "seal", "repeat", "score", "verify")
    )
    args = parser.parse_args()
    base = args.directory
    if args.action in STAGES:
        produce(base, args.action)
    elif args.action == "seal":
        result = hold_forecast(base)
        with (base / "holds.json").open("xb") as f:
            f.write(flight.encode(result))
        print(json.dumps(result))
    elif args.action == "score":
        print(json.dumps(assess(base)))
    else:
        for name in STAGES:
            folder = base / name
            with ProcessPoolExecutor(max_workers=4) as pool:
                from functools import partial

                sizes = list(
                    pool.map(
                        partial(fork_audit.replay, folder), cases(folder), chunksize=12
                    )
                )
            print(name, len(sizes), sum(sizes))
