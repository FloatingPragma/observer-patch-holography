"""Fixed clock comparisons on both standalone Collider panels from PR 1380."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from ...unison_dwell.read import receive
from ...unison_loom import reader, moment_map
from .. import clock, clock_trial, trial_booking
from ..wall_balance import power
from . import timing

PINS = {
    "validation": [
        "3d0d6611e6936141ac9fa65a62fd4ad0fd46003d53d4e45bb3b2a0484e9615e9",
        "d59ea125065c284a629c9bc0faecdc261ccfb0e2d9f1b1b8d7c80d6dd81e4439",
    ],
    "receivers": [
        "42742fb086bf672daaa0dca8c1e9354fa06b27819c427a64597d7dc18db84deb",
        "e2702e11ad55d955aca92e5dc89fb786fb572c866fc7b2702f36689c379df67e",
    ],
}
CUT = np.log(60 / 0.01)


def read(base, key):
    folder = base / "records" / key
    info, _, _, receipts = receive(folder)
    entry = dict(
        writes=info["passes"],
        receipts=receipts,
        files={f: trial_booking.digest(folder / f) for f in trial_booking.FILES},
    )
    # Validate the active payload at both receivers, including all signed readings.
    return entry, clock_trial.read(base, key, entry)


def inspect(info, tape, signs, speed):
    n = min(clock.STOP, info["passes"])
    mask = signs[:n, :, 0] != 0
    np.testing.assert_array_equal(mask, signs[:n, :, 1] != 0)
    m = reader.layout(info)
    contrast = tape["lo"][:n] - tape["hi"][:n]
    data = clock.design(info, contrast, mask.astype(int))
    _, tags = clock_trial.routes(info, m, data, mask)
    keep = data["write"] <= timing.WIDTH
    data, tags = data[keep], tags[keep]
    charge = (tags[:, 1] != 0) & (tags[:, 2] > 0)
    points = moment_map.bearings(info)
    left, right = m.pair.T
    d = np.max(np.arccos((points[left] * points[right]).sum(1)))
    budget = len(m.visits) * d / speed
    slots = dict(fast=budget / 0.95)
    if budget < 0.5:
        slots["half"] = 0.5
    p, check = timing.paths(
        info, contrast[: timing.WIDTH], m, m.visits, speed, tuple(slots.values())
    )

    def hand(d):
        return np.column_stack(
            [abs(clock.amplitude(d, x, y)) ** 2 for x, y in timing.ANGLES]
        )

    incoming = hand(data)
    delta = float(np.max(abs(incoming - p[:, 0])))
    if delta > 1e-6:
        raise ArithmeticError("changed activation probabilities")
    check.update(error=delta, minimum_fraction=budget)
    wait = data.copy()
    wait["age"] = tags[:, 0]

    def clip(q):
        if not np.all(np.isfinite(q)) or q.max() > 1 + 1e-9 or q.min() < 0:
            raise ValueError("invalid forecast")
        return np.clip(q, 1e-12, 1 - 1e-12)

    reference = dict(public=clip(incoming), receiver=clip(hand(wait)))
    bits = signs[: timing.WIDTH][mask[: timing.WIDTH]] > 0

    def measure(table, pairs):
        return dict(
            all=timing.stats(table, bits, pairs),
            charged=timing.stats(
                {k: q[charge] for k, q in table.items()}, bits[charge], pairs
            ),
        )

    result = dict(checks=check, wait=measure(reference, []))
    for j, name in enumerate(slots):
        result[name] = measure(
            dict(
                public=reference["public"],
                trip=clip(p[:, 1 + 2 * j]),
                trip_fixed=clip(p[:, 2 + 2 * j]),
            ),
            ["trip"],
        )
    return result


def deliveries(args):
    root, key, speed = args
    books, rows = zip(*(read(root / arm, key) for arm in timing.ARMS), strict=True)
    (info, tape, h), (ctrl, _, g) = rows
    if info != ctrl or any(
        books[0]["files"][file] != books[1]["files"][file]
        for file in ("home.json", "pass.npz")
    ):
        raise ValueError("different common channels")
    return key, books, info, tape, np.stack([h, g], axis=-1), speed


def case(args):
    key, books, info, tape, signs, speed = deliveries(args)
    result = inspect(info, tape, signs, speed)
    print(key, result["checks"], flush=True)
    return key, books, result


def summarize(rows):
    return {
        name: timing.pool({k: r[name] for k, r in rows.items() if name in r})
        for name in ("wait", "half", "fast")
    }


def digest(book):
    return sha256((json.dumps(book, indent=2) + "\n").encode()).hexdigest()


def combine(entries, aggregate=summarize):
    out = {}
    for j, (panel, pins) in enumerate(PINS.items()):
        keys = [f"L2-{426093 + 48000 * j + 1000 * i}" for i in range(48)]
        books = [{k: entries[k][0][a] for k in keys} for a in range(2)]
        if [digest(book) for book in books] != pins:
            raise ValueError("wrong paired settlements")
        rows = {key: entries[key][1] for key in keys}
        out[panel] = dict(cases=rows, pool=aggregate(rows))
    full = {k: v[1] for k, v in entries.items()}
    if len(full) != 96:
        raise ValueError("extra history")
    return dict(
        arms=timing.ARMS,
        calibration=timing.CALIBRATION,
        cut=CUT,
        pins=PINS.copy(),
        panels=out,
        pool=aggregate(full),
    )


def tasks(root):
    speed = json.loads((power.HERE / "power.json").read_bytes())["calibration"][
        "model"
    ]["speed"]
    return [
        (root / name, f"L2-{426093 + 48000 * j + 1000 * i}", speed)
        for i in range(48)
        for j, name in enumerate(PINS)
    ]


def save(entries):
    result = combine(entries)
    (timing.HERE / "replication.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["pool"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    with ProcessPoolExecutor(args.workers) as pool:
        save(
            {
                key: (books, result)
                for key, books, result in pool.map(case, tasks(args.root))
            }
        )
