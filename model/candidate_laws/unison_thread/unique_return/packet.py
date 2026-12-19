"""A separate delivery to 794, compared to both original recipients."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import law, run
from ..compass import archive
from ..ranging import packet as legs

HERE = Path(__file__).parent
VIEW = HERE / "view"
KEY = "L3-1573003"
HOME = 794
PLAN = "a04663622e3a0e9ea78e913d3817665ccc2285315b89ceda93e4cbbdc02ae703"
digest = archive.digest


def pins():
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed plan")
    return dict(
        plan=PLAN,
        case=KEY,
        source=digest(archive.ROOT / "manifest.json"),
        earlier=digest(legs.VIEW / (KEY + ".npz")),
    )


def export(root, dest):
    folder = root / KEY
    case = archive.cases()[KEY]
    if case["files"] != {k: digest(folder / k) for k in run.booking.FILES}:
        raise ValueError("wrong archive")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as f, np.load(folder / "versions.npz") as g:
        sample = log, dict(f), dict(g)
    if log["passes"] != case["writes"] or KEY != f"L{log['level']}-{log['seed']}":
        raise ValueError("wrong settlement")
    law.audit(*sample)
    seals = []
    for h in (0, 1279, HOME):
        info, tape, sign, stamp = law.deliver(*sample, h)
        if stamp["receiver"] != h or "seed" in info:
            raise ValueError("receiver")
        if not seals:
            original = info, tape, sign
        else:
            if (
                original[0] != info
                or stamp["active_sha256"] != seals[0]["active_sha256"]
            ):
                raise ValueError("journal")
            for k, b in original[1].items():
                np.testing.assert_array_equal(tape[k], b, strict=True)
            np.testing.assert_array_equal(sign, original[2], strict=True)
        seals.append(stamp)
    if seals[:2] != case["seals"]:
        raise ValueError("changed seals")
    header, _ = archive.inputs(KEY)
    got = legs.extract(header, info, tape)
    with np.load(legs.VIEW / (KEY + ".npz")) as old:
        for k, values in got.items():
            np.testing.assert_array_equal(old[k], values, strict=True)
    dest.mkdir(exist_ok=False)
    path = dest / "receiver.npz"
    np.savez_compressed(
        path,
        word=got["words"][:, HOME],
        peer=got["peers"][:, HOME],
        sign=sign[:, HOME],
        active_sign=sign,
    )
    meta = dict(
        **pins(),
        file=digest(path),
        seals=seals,
        writes=case["writes"],
        strict=case["strict"],
    )
    (dest / "receipt.json").write_text(json.dumps(meta, indent=1) + "\n")


def load(view=VIEW):
    meta = json.loads((view / "receipt.json").read_bytes())
    path = view / "receiver.npz"
    orig = archive.cases()[KEY]
    seals = meta["seals"]
    if (
        any(meta[k] != v for k, v in pins().items())
        or digest(path) != meta["file"]
        or seals[:2] != orig["seals"]
        or len(seals) != 3
        or seals[-1]["receiver"] != HOME
        or meta["writes"] != orig["writes"]
        or meta["strict"] != orig["strict"]
        or any(
            s["active_sha256"] != seals[0]["active_sha256"]
            or s["last_repair"] != orig["writes"]
            for s in seals
        )
    ):
        raise ValueError("custody")
    with np.load(path) as f:
        data = dict(f)
    sign = data.pop("active_sign")
    words, peers, _, _ = legs.read(KEY)
    np.testing.assert_array_equal(sign != 0, law.trigger(words))
    for name, full in zip(("word", "peer", "sign"), (words, peers, sign), strict=True):
        np.testing.assert_array_equal(full[:, HOME], data[name])
    return data, words, peers, sign


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
