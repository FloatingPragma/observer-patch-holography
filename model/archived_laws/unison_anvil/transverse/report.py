"""Calibrate on the two pilots, then score real deliveries in both directions."""

from functools import partial
from hashlib import sha256
import json
from pathlib import Path
import sys

from ...unison_return_field.replay import delivered
from ...unison_tally.meters import require
from ..corner import fit
from ..corner.calibrate import pilot, calibrate
from ..corner.release import settings
from . import law, scale, read
from .release import BOOK


def calibration(root):
    pairs = []
    hashes = {}
    for level, seed in law.PILOT:
        directory = root / f"cross-{seed}"
        hashes[seed] = sha256(
            (directory / "spindle" / "manifest.json").read_bytes()
        ).hexdigest()
        for hand, _, item, rows, _ in delivered(
            directory, law.LAW, settings(level, seed), partial(pilot, axial=False)
        ):
            if (hand, item["arm"]) == ("spindle", "blind"):
                pairs.extend(
                    (r["key"], r["eps"], [fit.Band(*v) for v in r["values"]])
                    for r in rows
                )
    dots, report = fit.learn(pairs)
    report["manifests"] = hashes
    return dots, report


def both(info, tape, name, arm, *, learned, earlier):
    data = read.prepare(info, tape, name)
    a = read.read(info, tape, name, arm, dots=learned, prepared=data)[0]
    b = read.read(info, tape, name, arm, dots=earlier, prepared=data)[0]
    require(len(a["events"]) == len(b["events"]), "same sample")
    scale_readings = scale.weigh(*data[:2], info["neighbors"], info["partners"])
    return dict(primary=a, transfer=b["counts"], scale=scale_readings), {}


def evaluate(old, root, book):
    learned, training = calibration(root)
    earlier, first = calibrate(old)
    cases = {}
    for level, seed in book:
        for directory, src in (
            (root / f"cross-{seed}", law),
            (root / f"axial-{seed}", law.corner),
        ):
            for name, key, item, r, _ in delivered(
                directory,
                src.LAW,
                settings(level, seed),
                partial(both, learned=learned, earlier=earlier),
            ):
                tag = "/".join((directory.name, name, key))
                r["manifest"] = sha256(
                    (directory / name / "manifest.json").read_bytes()
                ).hexdigest()
                cases[tag] = r
                print(tag, r["primary"]["counts"], r["scale"]["counts"], flush=True)
    require(len(cases) == 8 * len(book), "all arms and hands")
    return dict(training=training, transfer_manifest=first["manifest"], cases=cases)


if __name__ == "__main__":
    old, root, out = map(Path, sys.argv[1:4])
    result = evaluate(old, root, BOOK)
    out.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
