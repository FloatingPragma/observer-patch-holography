"""Read proper time with all angular settings specified in the closing frame."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial
from ..wall_balance import power
from . import replication, timing

CUT = np.log(16 / 0.01)


def analyze(info, tape, signs, speed):
    m = reader.layout(info)
    n = min(info["passes"], clock.STOP)
    mask = signs[:n, :, 0] != 0
    np.testing.assert_array_equal(mask, signs[:n, :, 1] != 0)
    difference = tape["lo"][:n] - tape["hi"][:n]
    d = clock.design(info, difference, mask.astype(int))
    _, tags = clock_trial.routes(info, m, d, mask)
    use = d["write"] <= timing.WIDTH
    keep = (tags[use, 1] != 0) & (tags[use, 2] > 0)
    probs, diag = timing.paths(
        info, difference[: timing.WIDTH], m, m.visits, speed, (1.0,), closing_frame=True
    )
    ref = np.column_stack(
        [abs(clock.amplitude(d[use], x, y)) ** 2 for x, y in timing.ANGLES]
    )
    delta = float(np.max(abs(probs[:, 2] - ref)))
    if delta > 1e-6 or not np.all((probs >= 0) & (probs < 1 + 1e-10)):
        raise ValueError("wrong stationary calibration")
    np.testing.assert_allclose(probs[:, 0], probs[:, 2], rtol=0, atol=1e-12)
    bits = signs[: timing.WIDTH][mask[: timing.WIDTH]] > 0

    def test(eligible):
        p = np.clip(ref[eligible], 1e-12, 1 - 1e-12)
        q = np.clip(probs[eligible, 1], 1e-12, 1 - 1e-12)
        b = bits[eligible]
        lr = np.where(b, np.log(p / q), np.log((1 - p) / (1 - q))).sum(axis=0)
        aff = np.log(np.sqrt(p * q) + np.sqrt((1 - p) * (1 - q))).sum(axis=0)
        return dict(
            n=len(b),
            advantage=dict(trip=lr.tolist()),
            log_affinity=dict(trip=aff.tolist()),
        )

    return dict(
        all=test(slice(None)), charged=test(keep), error=delta, peak=diag["peak_speed"]
    )


def case(args):
    key, books, info, tape, signs, speed = replication.deliveries(args)
    row = analyze(info, tape, signs, speed)
    print(key, row["error"], flush=True)
    return key, books, row


def run(root, workers):
    with ProcessPoolExecutor(workers) as pool:
        entries = {k: (b, r) for k, b, r in pool.map(case, replication.tasks(root))}
    result = replication.combine(entries, timing.pool)
    originals = json.loads((timing.HERE / "timing.json").read_bytes())
    result["pins"]["fresh"] = originals["pins"]
    fresh = {}
    for key, info, tape, *_ in power.receipts("fresh"):
        signs = []
        for arm, pin in zip(timing.ARMS, originals["pins"], strict=True):
            base = power.HERE / "fresh" / arm
            signs.append(clock_trial.read(base, key, power.manifest(base, pin)[key])[2])
        fresh[key] = analyze(info, tape, np.stack(signs, axis=-1), originals["speed"])
    result["panels"]["fresh"] = dict(cases=fresh, pool=timing.pool(fresh))
    rows = {
        k: r for panel in result["panels"].values() for k, r in panel["cases"].items()
    }
    if len(rows) != 100:
        raise ValueError("incomplete panels")
    result.update(pool=timing.pool(rows), cut=CUT)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    data = run(args.root, args.workers)
    (timing.HERE / "closing.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(data["pool"])
