"""Other first-offer preparation and the additional received comparisons at 110."""

from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

from ..reader import arrangements
from . import cross_run as run

s = run.s
VIEW = run.HERE / "volume_view"
BOOK = {k: (d, m, 436) for k, (d, m) in run.BOOK.items() if d}


def pin():
    return dict(**run.pin(), volume=s.digest(run.HERE / "VOLUME_PLAN.md"))


def extra(sample, meta):
    h, t, _, seal = s.law.deliver(*sample, 110)
    if seal["active_sha256"] != meta["seals"][0]["active_sha256"] or "seed" in h:
        raise ValueError("wrong copy")
    _, _, _, a, _, x = arrangements(h, t["lab"])
    return dict(
        gain4=(x - a)[3], opening5=(t["lo"][4] + t["hi"][4]) / 2, closing4=t["close"][3]
    ), seal


def one(job):
    kernel, root, key, setting = job
    sample = run.execute(setting, kernel)
    s.check_replay(sample, run.execute(setting))
    data, meta = run.packet(sample, setting)
    other, seal = extra(sample, meta)
    name = root / (key + ".npz")
    np.savez_compressed(name, **data, **other)
    return key, dict(meta, receiver110=seal, file=s.digest(name))


def read(replay=False):
    prior = json.loads((run.VIEW / "manifest.json").read_bytes())["cases"]
    for key, setting in run.BOOK.items():
        sample = run.execute(setting)
        data, meta = run.packet(sample, setting)
        if dict(meta, file=prior[key]["file"]) != prior[key]:
            raise ValueError("old digest or seal")
        other, seal = extra(sample, meta)
        yield dict(data, **other), seal
    book = json.loads((VIEW / "manifest.json").read_bytes())
    cases = book.pop("cases")
    if book != pin() or cases.keys() != BOOK.keys():
        raise ValueError("set of histories")
    with ZipFile(VIEW / "recordings.zip") as archive:
        for key, setting in BOOK.items():
            meta = cases[key]
            raw = archive.read(key + ".npz")
            if sha256(raw).hexdigest() != meta["file"] or meta["setting"] != list(
                setting
            ):
                raise ValueError("wrong variant")
            with np.load(BytesIO(raw), allow_pickle=False) as payload:
                data = dict(payload)
            if replay:
                sample = run.execute(setting)
                pref, receipt = run.packet(sample, setting)
                other, seal = extra(sample, receipt)
                if dict(receipt, receiver110=seal, file=meta["file"]) != meta:
                    raise ValueError("new digest or seal")
                for k, v in dict(pref, **other).items():
                    np.testing.assert_array_equal(data[k], v, strict=True)
            yield data, meta["receiver110"]


if __name__ == "__main__":
    root = Path(sys.argv[2])
    s.repeat.generate(Path(sys.argv[1]), root, BOOK, pin(), task=one)
    run.run.old.packet.pack(root, Path(sys.argv[3]), BOOK)
