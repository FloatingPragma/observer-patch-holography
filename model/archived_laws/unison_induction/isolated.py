"""An isolated charge. No controller after preparation. The final law remains open."""

from hashlib import sha256
import json
from pathlib import Path
import sys
import zipfile

import numpy as np
from .law import KERNEL, collider, settle
from .records import receive, require, require_pair
from .release import pack, restore


class Pair:
    earlier = False

    def open(self, loads, ballot, settings):
        loads[:] = 1
        loads[0], loads[11] = 2, 0
        settings[:] = 0
        settings[0] = 1

    def offers(self, t, ends, lo, hi):
        pass


def compare(seed, service=None, archive=None):
    """Compare laws at matched noise. No observer gets that extra information."""
    rows = {}
    for arm in ("minus", "idle", "plus"):
        raw = pack(settle(0, seed, arm, service, Pair()))
        if service:
            require(raw == pack(settle(0, seed, arm, fixture=Pair())), "replay")
        if archive is not None:
            archive.writestr(f"{seed}-{arm}.npz", raw)
        sample = restore(raw)
        rows[arm] = receive(sample, arm)
        require_pair(rows[arm])
        if arm == "minus":
            base = sample
        if arm == "idle":
            for actual, expected in zip(sample[1:], base[1:], strict=True):
                require(actual.keys() == expected.keys(), "changed keys")
                for k, v in actual.items():
                    require(np.array_equal(v, expected[k]), "free phase visible")
            require(sample[0] == dict(base[0], law="unison_induction_idle"), "changed report")
    a, b = rows["minus"], rows["plus"]
    for key in ("hands", "codes", "lab"):
        require(np.array_equal(a[key], b[key]), "charge affected route")
    delta = a["series"]["close"] - b["series"]["close"]
    require(np.max(np.abs(delta - 2 * np.rint(delta / 2))) < 1.0e-10, "unpaired flux")
    require(np.max(abs(delta)) < 2.000000001, "outside register")
    y = np.argwhere(a["hands"] > 0)
    return dict(
        seed=seed, reports=len(delta), electric_change=bool(np.any(abs(delta) > 1)), capture=y.tolist()
    )


def run(root, folder):
    folder.mkdir(exist_ok=False, parents=True)
    file = folder / "isolated.zip"
    with collider(root) as forward, zipfile.ZipFile(file, "x", zipfile.ZIP_DEFLATED) as z:
        records = [compare(i, forward, z) for i in range(29400000, 29400032)]
    manifest = dict(
        law="Unison Induction",
        status="The final law remains open.",
        kernel=KERNEL,
        numpy=np.__version__,
        releases={file.name: sha256(file.read_bytes()).hexdigest()},
        records=records,
    )
    (folder / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
    print("Unison Induction. The final law remains open.")
    print(
        dict(
            triples=len(records),
            moved=sum(r["electric_change"] for r in records),
            hits=sum(bool(r["capture"]) for r in records),
        )
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
