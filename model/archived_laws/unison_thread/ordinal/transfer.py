"""Bound the last target's rank from the other four, with source locations free."""

import argparse
import json
from pathlib import Path
from hashlib import sha256

import numpy as np
from . import read, audit, projection

HERE = read.HERE
KEY = "L3-1513001"
TARGETS = [703, 767, 831, 895, 959]
CHOICES = (("reply", 190), ("one_later", 143), ("one_later", 189))


def predict(four):
    # Sort tied labels with negative coefficients first.
    c = projection.C[:4]
    order = np.lexsort((np.broadcast_to(c, four.shape), four), axis=1)
    prefix = np.cumsum(c[order], axis=1)
    possible = prefix.min(axis=1) >= 0
    before = np.column_stack([np.zeros(len(four), dtype=int), prefix[:, :-1]])
    last = np.where(before < 3, np.arange(4), -1).max(axis=1)
    target = np.take_along_axis(order, last[:, None], axis=1)[:, 0]
    return possible, four[np.arange(len(four)), target]


def test_table(data, homes):
    usable = (data >= 0).all(axis=1)
    x = data[usable].astype("i8")
    if not len(x):
        return dict(complete=0)
    mask, limit = predict(x[:, :4])
    gap = np.where(mask, x[:, 4] - limit, 0)
    # The outcome agrees exactly with the feasibility certificate.
    if projection.project(x[gap <= 0]) is None:
        raise ValueError("rejected a feasible reading")
    witness = None
    if (gap > 0).any():
        j = int(gap.argmax())
        witness = dict(
            source=int(homes[usable][j]), readings=x[j].tolist(), bound=int(limit[j])
        )
        for row in x[gap > 0]:
            if projection.project(row[None, :]) is not None:
                raise ValueError("wrong exclusion")
    return dict(
        complete=int(usable.sum()),
        applicable=int(mask.sum()),
        violations=int((gap > 0).sum()),
        max_gap=max(0, int(gap.max())),
        witness=witness,
    )


def export(root, target):
    digest = read.run.booking.digest
    if digest(root / "manifest.json") != digest(
        read.run.HERE / "confirm_view/manifest.json"
    ):
        raise ValueError("wrong archive")
    samples = []
    for who in [0, 1279]:
        info, tape, _, seals = read.run.receive(KEY, who, root)
        if seals[0]["active_sha256"] != seals[1]["active_sha256"]:
            raise ValueError("disagreeing copies")
        lab = tape["lab"]
        homes = np.setdiff1d(np.arange(len(info["faces"])), TARGETS)
        if who == 0:
            first = min(i for _, i in CHOICES)
            last = max(i for _, i in CHOICES) + 48
            if last > info["passes"]:
                raise ValueError("short delivery")
            # Read actual slot layers from the appointment table.
            mesh = read.order.arrangements(info, lab)
            base, left, right = mesh[:3]
            orders = [
                read.order.layers(base, left[k], right[k]) for k in range(first, last)
            ]
            out, back = read.sweep(base.pair, orders, np.array(TARGETS))
            tables = [
                read.replies(out, back, int(name == "one_later"))[t - first] + first
                for name, t in CHOICES
            ]
            del mesh, base, left, right
        else:
            tables = [
                audit.compare(lab, t, TARGETS, name, t + 48) for name, t in CHOICES
            ]
        values = np.stack(
            [
                np.where(row[homes] <= t + 48, row[homes], -1)
                for row, (_, t) in zip(tables, CHOICES, strict=True)
            ]
        ).astype("<i2")
        samples.append(values)
        del lab, tape
    np.testing.assert_array_equal(*samples)
    target.mkdir(parents=True, exist_ok=True)
    f = target / "times.npy"
    np.save(f, samples[0], allow_pickle=False)
    pin = dict(
        key=KEY,
        file=digest(f),
        manifest=digest(root / "manifest.json"),
        seals=seals,
        plan=digest(HERE / "TRANSFER_PLAN.md"),
        basis=digest(HERE / "projection.json"),
        targets=TARGETS,
        choices=CHOICES,
    )
    f.with_suffix(".json").write_text(json.dumps(pin, indent=1) + "\n")


def report():
    digest = read.run.booking.digest
    f = HERE / "times.npy"
    receipts = read.run.HERE / "confirm_view/manifest.json"
    pin = json.loads(f.with_suffix(".json").read_bytes())
    if (
        pin["key"] != KEY
        or pin["file"] != digest(f)
        or pin["manifest"] != digest(receipts)
        or pin["seals"] != json.loads(receipts.read_bytes())["cases"][KEY]["seals"]
        or pin["basis"] != digest(HERE / "projection.json")
        or pin["plan"] != digest(HERE / "TRANSFER_PLAN.md")
        or pin["targets"] != TARGETS
        or pin["choices"] != [list(c) for c in CHOICES]
    ):
        raise ValueError("wrong archive")
    homes = np.setdiff1d(np.arange(1280), TARGETS)
    samples = np.load(f, allow_pickle=False)
    if samples.shape != (3, len(homes), 5):
        raise ValueError("wrong comparison")
    return dict(
        booking=sha256(f.with_suffix(".json").read_bytes()).hexdigest(),
        cases=[
            dict(table=name, label=t, **test_table(rows, homes))
            for (name, t), rows in zip(CHOICES, samples, strict=True)
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--dest", type=Path)
    args = parser.parse_args()
    if args.archive:
        if not args.dest:
            parser.error("supply --dest")
        export(args.archive, args.dest)
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
