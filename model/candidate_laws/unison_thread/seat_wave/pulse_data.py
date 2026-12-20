"""Extract write-5 meter readings of earlier full settlements. No partial runs."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from ..seat_diamond import read as census, settle as s
from .settle import HERE

FILE = HERE / "impulses.npz"


def rows():
    return [v for k, v in census.load().items() if not k[2] and len(k[1]) <= 2]


def extract(r):
    key = s.name(r)
    sample = s.execute(key)
    if s.packet(sample, r["setting"]) != r:
        raise ValueError("different history")
    h, t, _, _ = s.s.law.deliver(*sample, 105)
    prefix = sha256()
    for field in ["lo", "hi", "lab", "rate", "close"]:
        prefix.update(t[field][:3].tobytes())
    prefix.update(t["lab"][3].tobytes())
    prefix.update(t["rate"][3].tobytes())
    mesh, _, w, _, _ = s.data(h, t)
    return (
        prefix.hexdigest(),
        w[3].astype("u1"),
        (t["hi"][4] + t["lo"][4]) / 2,
        t["rate"][4],
        s.circuits(mesh)[1].astype("i1"),
    )


def write(dest):
    panel = rows()
    with ProcessPoolExecutor(max_workers=3) as pool:
        prefix, w, opening, traces, c = zip(*pool.map(extract, panel))
    if any(not np.array_equal(m, c[0]) for m in c):
        raise ValueError("different geometry")
    np.savez_compressed(
        dest,
        full=[r["full"] for r in panel],
        prefix=prefix,
        w=w,
        opening=opening,
        traces=traces,
        c=c[0],
        plan=s.s.digest(HERE / "IMPULSE_PLAN.md"),
    )
    print(len(panel), s.s.digest(dest))


def read():
    panel = rows()
    with np.load(FILE, allow_pickle=False) as f:
        if list(f["full"]) != [r["full"] for r in panel] or f[
            "plan"
        ].item() != s.s.digest(HERE / "IMPULSE_PLAN.md"):
            raise ValueError("different panel")
        for m in s.MASKS:
            idx = [i for i, r in enumerate(panel) if s.name(r)[0] == m]
            settings = [s.name(panel[i])[1] for i in idx]
            if any(f["w"][i].tobytes() != s.b64decode(panel[i]["words"]) for i in idx):
                raise ValueError("wrong words")
            if (
                settings != sorted(settings)
                or settings[0]
                or len(set(f["prefix"][idx])) != 1
            ):
                raise ValueError("wrong background")
            yield (
                m,
                settings,
                f["w"][idx].astype(int),
                f["opening"][idx],
                f["traces"][idx],
                f["c"].astype(float),
            )


if __name__ == "__main__":
    write(Path(sys.argv[1]))
