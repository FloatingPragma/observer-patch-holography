"""Freeze reports from complete unmodified Thread settlements."""

from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

from ..seat_joint import run

s = run.s
HERE = Path(__file__).parent
VIEW = HERE / "view"
BOOK = {str(i): i for i in range(1892001, 1892004)}


def pin():
    return dict(
        collider=run.pin()["collider"],
        kernel=run.pin()["kernel"],
        source=run.pin()["source"],
        numpy=np.__version__,
        plan=s.digest(HERE / "PLAN.md"),
    )


def packet(sample):
    seals = s.run.check_copies(*sample)
    info, tape, _, seal = s.law.deliver(*sample, 0)
    if seal != seals[0] or "seed" in info:
        raise ValueError("delivery")
    n = min(24, info["passes"])
    head, t = run.old.prior.window.through(info, tape, n)
    data = dict(
        header=np.array(json.dumps(head, sort_keys=True)),
        lab=t["lab"],
        opening=t["lo"][0] - t["hi"][0],
        rate=tape["rate"][:n],
    )
    return data, dict(
        writes=info["passes"],
        strict=info["strict_repairs"],
        full=run.old.feedback.full_digest(sample),
        seals=seals,
    )


def one(job):
    kernel, root, key, seed = job
    sample = s.law.settle(2, seed, kernel)
    s.check_replay(sample, s.law.simulate(2, seed, late=True))
    data, meta = packet(sample)
    path = root / (key + ".npz")
    np.savez_compressed(path, **data)
    return key, dict(meta, file=s.digest(path))


def read(replay=False):
    from hashlib import sha256

    manifest = json.loads((VIEW / "manifest.json").read_bytes())
    cases = manifest.pop("cases")
    if manifest != pin() or cases.keys() != BOOK.keys():
        raise ValueError("different plan, implementation or starts")
    with ZipFile(VIEW / "recordings.zip") as archive:
        for key, seed in BOOK.items():
            raw = archive.read(key + ".npz")
            meta = cases[key]
            if sha256(raw).hexdigest() != meta["file"]:
                raise ValueError("changed packet")
            with np.load(BytesIO(raw), allow_pickle=False) as data:
                if replay:
                    rebuilt, receipt = packet(s.law.simulate(2, seed, late=True))
                    if meta != dict(receipt, file=meta["file"]):
                        raise ValueError("replay")
                    for name, val in rebuilt.items():
                        np.testing.assert_array_equal(data[name], val, strict=True)
                yield (
                    key,
                    json.loads(data["header"].item()),
                    data["lab"],
                    data["opening"],
                    data["rate"],
                )


if __name__ == "__main__":
    root = Path(sys.argv[2])
    s.repeat.generate(Path(sys.argv[1]), root, BOOK, pin(), task=one)
    run.old.packet.pack(root, Path(sys.argv[3]), BOOK)
