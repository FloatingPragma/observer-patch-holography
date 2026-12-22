"""Recover real loop measurements after verifying the two complete deliveries."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import law, window
from ..passage import phase, settle

HERE = Path(__file__).parent
ROOT = HERE / "loops"
PIN = "c255e02d6834ead33c11b8f664b07974ab64b3fbcd578f8b8f3378ee8c56b0df"
PLAN = "f034b7c7a42687490ea7f2835512a82d6c7094a9e17181aef1be6123906bf4a0"


def _header():
    if (
        settle.digest(phase.ROOT / "manifest.json") != PIN
        or settle.digest(HERE / "PLAN.md") != PLAN
    ):
        raise ValueError("unexpected source or plan")
    return dict(source=PIN, plan=PLAN, prefix=settle.digest(phase.ROOT / "hashes.json"))


def extract(root, key, row):
    d = root / key
    if row["files"] != {k: settle.digest(d / k) for k in settle.run.booking.FILES}:
        raise ValueError("changed full files")
    log = json.loads((d / "home.json").read_bytes())
    if (
        key != f"L{log['level']}-{log['seed']}"
        or row["writes"] != log["passes"]
        or row["strict"] != log["strict_repairs"]
    ):
        raise ValueError("wrong start")
    with np.load(d / "pass.npz") as a, np.load(d / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    law.audit(log, tape, book)
    info, meters, signs = settle.read(key, phase.ROOT, True)
    receivers = (0, len(info["faces"]) - 1)
    first = None
    for home, seal in zip(receivers, row["seals"], strict=True):
        header, delivered, hands, check = law.deliver(log, tape, book, home)
        if check != seal or check["receiver"] != home or "seed" in header:
            raise ValueError("failed seal")
        if first is None:
            first = (header, delivered, hands)
        else:
            if header != first[0] or delivered.keys() != first[1].keys():
                raise ValueError("divergent copies")
            for k in delivered:
                np.testing.assert_array_equal(delivered[k], first[1][k], strict=True)
            np.testing.assert_array_equal(hands, first[2], strict=True)
        t = info["passes"]
        head, prefix = window.through(header, delivered, t)
        if head != info or prefix.keys() != meters.keys():
            raise ValueError("different window")
        for k in prefix:
            np.testing.assert_array_equal(prefix[k], meters[k], strict=True)
        np.testing.assert_array_equal(signs, hands[:t], strict=True)
    return delivered["rate"][:t, :, [0, 2]].copy()


def export(root, dest):
    if settle.digest(root / "manifest.json") != PIN:
        raise ValueError("different bookings")
    head = _header()
    dest.mkdir(exist_ok=False, parents=True)
    files = {}
    for key, row in settle.cases(root, True).items():
        data = extract(root, key, row)
        file = dest / (key + ".npz")
        np.savez_compressed(file, real=data)
        files[key] = settle.digest(file)
        print(key, data.shape, flush=True)
    (dest / "hashes.json").write_text(
        json.dumps(dict(**head, files=files), indent=1) + "\n"
    )


def receive(key, root=ROOT):
    meta = json.loads((root / "hashes.json").read_bytes())
    if any(meta[k] != v for k, v in _header().items()) or list(meta["files"]) != list(
        settle.cases(phase.ROOT, True)
    ):
        raise ValueError("unverified measurement archive")
    file = root / (key + ".npz")
    if settle.digest(file) != meta["files"][key]:
        raise ValueError("altered loop readings")
    info, tape, _ = settle.read(key, phase.ROOT, True)
    with np.load(file) as data:
        real = data["real"]
    if (
        real.shape != (info["passes"], np.max(info["faces"]) + 1, 2)
        or not np.isfinite(real).all()
    ):
        raise ValueError("wrong real meter shape")
    return info, tape, real


if __name__ == "__main__":
    export(Path(sys.argv[1]), Path(sys.argv[2]))
