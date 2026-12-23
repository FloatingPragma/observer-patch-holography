"""Evaluate the frozen comparisons on the three receipts for every booking."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from model.candidate_laws.unison_spindle.relative_orientation import step
from . import ahead, scores, travel, replay
from .generate import ARMS, KEYS, REVISION


def process(info, tape, signs, mode):
    grid = travel.reader.layout(info)
    codes = travel.two_codes(grid, info)
    one = travel.first(grid, codes[0], tape["lo"][0] - tape["hi"][0])
    words = travel.memory(one, signs[0], mode)
    star = ahead.stars(grid)
    frozen = ahead.forecast(star, one, words, signs[0], mode)
    two = travel.second(grid, one, codes[1], tape["lo"][1] - tape["hi"][1])
    early = ahead.reveal(frozen, two, signs[1])
    rows = travel.observations(one, two, words, signs, mode)
    return rows, early, star.sites[:, 0]


def run(root):
    ledgers = {}
    ordinary = []
    counts = []
    addresses = sha256()
    rows = {a: [] for a in ARMS}
    early = {a: [] for a in ARMS}
    reports = 0
    omitted = []
    for key in KEYS:
        ledgers[key], packets = replay.matched(root, key)
        info, tape, _ = packets["projection"]
        reports += info["passes"]
        if info["passes"] < 2:
            omitted.append(key)
            continue
        ordinary.append((key, [packets["projection"], packets["loom"]]))
        fixed = None
        for arm in ARMS:
            mode = "loom" if arm == "loom" else "spindle"
            d, e, sites = process(*packets[arm], mode)
            if fixed is not None:
                np.testing.assert_array_equal(fixed, sites)
            fixed = sites
            rows[arm].append(d)
            early[arm].append(e)
        addresses.update(np.asarray(fixed, dtype="<i4").tobytes() + b"\xff" * 4)
        counts.append(len(fixed))
    pins = replay.manifests(ledgers)
    out = dict(
        ldc=REVISION,
        memory=sha256(
            (root / "projection/overlay/docs/kernel/weave.js").read_bytes()
        ).hexdigest(),
        pins=pins,
        reports_per_arm=reports,
        omitted=omitted,
        targets=dict(
            minimum=min(counts), maximum=max(counts), digest=addresses.hexdigest()
        ),
        field=step.measure_step(ordinary),
    )
    for arm in ARMS:
        mode = "loom" if arm == "loom" else "spindle"
        out[arm] = scores.summarize(rows[arm], early[arm], mode)
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    print(json.dumps(run(opt.root), indent=2, allow_nan=False))
