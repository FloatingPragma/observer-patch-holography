"""Reverse designated offers and run each entire sphere to consent both ways."""

import json
from pathlib import Path
import sys
import numpy as np
from . import settle as s


def chosen():
    items = json.loads((s.HERE / "selection.json").read_bytes())
    key = items["choice"]
    return key, items["cases"][key]["selected"]


def arms(setting=None):
    key, trip = setting or chosen()
    first, far = trip["moves"][0], trip["moves"][trip["at"]]
    return {
        f"{key}-{name}": (int(key.split("-")[1]), changes)
        for name, changes in (
            ("launch", [first]),
            ("far", [far]),
            ("both", [first, far]),
        )
    }


def pin():
    return dict(
        collider=s.run.booking.KERNEL,
        kernel=s.run.KERNEL_HASH,
        selection=s.digest(s.HERE / "selection.json"),
    )


def one(job):
    kernel, root, key, (seed, changes) = job
    level = int(key.split("-")[0][1:])

    def toggle(index, pairs, ids, loads):
        mask = np.zeros(len(pairs), bool)
        for t, i, j in changes:
            if t == index + 1:
                mask[ids[pairs.index((min(i, j), max(i, j)))]] = True
        if mask.any():
            return ("swap", mask)
        return None

    with s.versions.active_reads(s.law.trigger):
        sample = s.law._tag(*s.shuttle.settle(level, seed, kernel, offer_order=toggle))
        s.check_replay(
            sample,
            s.law._tag(
                *s.shuttle.simulate(level, seed, 0, late=True, offer_order=toggle)
            ),
        )
    seals = s.run.check_copies(*sample)
    log, tape, book = sample
    dest = root / key
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    print(key, log["passes"], flush=True)
    return key, dict(
        swaps=changes,
        writes=log["passes"],
        strict=log["strict_repairs"],
        seals=seals,
        files={f: s.digest(dest / f) for f in s.run.booking.FILES},
    )


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), arms(), pin(), task=one)
