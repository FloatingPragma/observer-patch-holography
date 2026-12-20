"""Copy the measured divergence from 794's sealed reports. No field replay."""

import json
from pathlib import Path
import sys

import numpy as np

from ...unison_loom import reader
from .. import law, run
from ..compass import archive
from ..ranging import packet as legs
from ..unique_return import packet as old

HERE = Path(__file__).parent
VIEW = HERE / "view"
KEY = old.KEY
START, END = 642, 1060
FIRST, LAST = 366, 1400
digest = archive.digest


def edges(header):
    return np.array(reader.layout(header).pair).T


def divergence(mean, edges):
    a, b = edges
    if not (a < b).all():
        raise ValueError("edge orientation")
    index = np.r_[a, b]
    return np.array([np.bincount(index, weights=np.r_[row, -row]) for row in mean])


def pins():
    return dict(
        plan=digest(HERE / "PLAN.md"),
        followup=digest(HERE / "FOLLOWUP.md"),
        orders=digest(HERE / "ORDER_PLAN.md"),
        bit=digest(HERE / "BIT_PLAN.md"),
        zero_ties_excluded=True,
        delivery=digest(old.VIEW / "receipt.json"),
        manifest=digest(archive.ROOT / "manifest.json"),
        case=KEY,
        home=old.HOME,
        opening_first=FIRST + 1,
        opening_last=LAST,
    )


def export(root, dest):
    folder = root / KEY
    case = archive.cases()[KEY]
    if digest(root / "manifest.json") != pins()["manifest"] or case["files"] != {
        k: digest(folder / k) for k in run.booking.FILES
    }:
        raise ValueError("archive")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as f, np.load(folder / "versions.npz") as g:
        sample = log, dict(f), dict(g)
    law.audit(*sample)
    meta = json.loads((old.VIEW / "receipt.json").read_bytes())
    if meta["source"] != pins()["manifest"] or meta["seals"][:2] != case["seals"]:
        raise ValueError("earlier receipt")
    head, _ = archive.inputs(KEY)
    previous = None
    for expected in meta["seals"]:
        info, tape, sign, stamp = law.deliver(*sample, expected["receiver"])
        if stamp != expected or "seed" in info or info["ballots"] != head["ballots"]:
            raise ValueError("seal or ballots")
        if np.any(abs(tape["close"][FIRST - 1 : LAST - 1]) == 0.5):
            raise ValueError("possible tie with zero")
        got = legs.extract(head, info, tape)
        with np.load(legs.VIEW / (KEY + ".npz")) as prior:
            for k, v in got.items():
                np.testing.assert_array_equal(v, prior[k], strict=True)
        with np.load(old.VIEW / "receiver.npz") as prior:
            np.testing.assert_array_equal(sign, prior["active_sign"], strict=True)
        mean = (tape["lo"][FIRST:LAST] + tape["hi"][FIRST:LAST]) / 2
        if previous is not None:
            np.testing.assert_array_equal(mean, previous, strict=True)
        previous = mean
    if stamp["receiver"] != old.HOME or mean.shape != (1034, 1920):
        raise ValueError("wrong delivery")
    measured = divergence(mean, edges(info))
    # Rebuild incidence independently from common sides in the delivered mesh.
    sides = {}
    for i, f in enumerate(info["faces"]):
        for j in range(3):
            sides.setdefault(tuple(sorted((f[j - 1], f[j]))), []).append(i)
    check = np.zeros_like(measured)
    for row, side in zip(mean.T, sorted(sides), strict=True):
        a, b = sides[side]
        check[:, a] += row
        check[:, b] -= row
    np.testing.assert_allclose(measured, check, atol=1e-11, rtol=0)
    dest.mkdir(exist_ok=False)
    target = dest / "openings.npz"
    np.savez_compressed(target, divergence=measured)
    (dest / "receipt.json").write_text(
        json.dumps(dict(**pins(), file=digest(target)), indent=1) + "\n"
    )


def delivery(view=VIEW):
    path = view / "openings.npz"
    if json.loads((view / "receipt.json").read_bytes()) != dict(
        **pins(), file=digest(path)
    ):
        raise ValueError("opening custody")
    with np.load(path) as data:
        y = data["divergence"].astype(float)
    if (
        y.shape != (1034, 1280)
        or not np.isfinite(y).all()
        or abs(y.sum(1)).max() > 1e-9
    ):
        raise ValueError("bad divergence")
    return y


def meters(view=VIEW):
    return delivery(view)[START - FIRST : END - FIRST]


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
