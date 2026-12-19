"""Audit all settlements, then separate pre-release settings from answers."""

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import shutil
import numpy as np
from ...chime import sphere
from .. import law, run
from . import settle as s

VIEW = s.HERE / "view"


def trial(job):
    path, case = job
    log = json.loads((path / "home.json").read_bytes())
    if case["files"] != {f: s.digest(path / f) for f in run.booking.FILES}:
        raise ValueError("wrong files")
    with np.load(path / "pass.npz") as tape, np.load(path / "versions.npz") as book:
        sample = log, dict(tape), dict(book)
    law.audit(*sample)
    first = None
    for h, se in zip(s.RECEIVERS, case["seals"], strict=True):
        info, record, _, seal = law.deliver(*sample, h)
        if (
            "seed" in info
            or seal != se
            or seal["receiver"] != h
            or info["passes"] != case["writes"]
            or case["strict"] != 11
            or info["passes"] < 2
            or se["active_sha256"] != case["seals"][0]["active_sha256"]
        ):
            raise ValueError("bad receipt")
        words = sphere._codes(info).reshape(80, -1, 3)
        head = dict(
            ballot=np.asarray(info["ballots"], dtype=np.uint8),
            initial=np.asarray(info["initial_loads"], dtype=np.uint8),
            close=record["close"][0],
            words=words[:, 0],
            lab=record["lab"][0].astype(np.uint8),
        )
        answer = dict(
            words=words[:, 1],
            lab=record["lab"][1].astype(np.uint8),
            lo=record["lo"][1],
            hi=record["hi"][1],
        )
        if first is None:
            first = head, answer
        else:
            for a, b in zip(first, (head, answer), strict=True):
                for key in a:
                    np.testing.assert_array_equal(a[key], b[key], strict=True)
    return first


def export(root, section, target):
    pin = root / "manifest.json"
    m = json.loads(pin.read_bytes())
    if any(m[k] != v for k, v in s.pin(section).items()) or list(m["cases"]) != list(
        s.book(section)
    ):
        raise ValueError("wrong specification")
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(trial, [(root / key, r) for key, r in m["cases"].items()]))
    target.mkdir(exist_ok=False, parents=True)
    shutil.copyfile(pin, target / "manifest.json")
    hashes = {"manifest.json": s.digest(pin)}
    for i, name in enumerate(("before.npz", "reply.npz")):
        cols = {k: np.stack([r[i][k] for r in rows]) for k in rows[0][i]}
        np.savez_compressed(target / name, **cols)
        hashes[name] = s.digest(target / name)
    (target / "hashes.json").write_text(json.dumps(hashes, indent=1) + "\n")


def read(section, answer=False):
    view = VIEW / section
    hashes = json.loads((view / "hashes.json").read_bytes())
    name = "reply.npz" if answer else "before.npz"
    if any(s.digest(view / k) != hashes[k] for k in ("manifest.json", name)):
        raise ValueError("changed packet")
    m = json.loads((view / "manifest.json").read_bytes())
    if any(m[k] != v for k, v in s.pin(section).items()) or list(m["cases"]) != list(
        s.book(section)
    ):
        raise ValueError("changed experiment")
    with np.load(view / name) as f:
        data = dict(f)
    if any(len(x) != len(m["cases"]) for x in data.values()):
        raise ValueError("missing cases")
    return {
        key: {col: value[i] for col, value in data.items()}
        for i, key in enumerate(m["cases"])
    }


if __name__ == "__main__":
    export(Path(sys.argv[2]), sys.argv[1], Path(sys.argv[3]))
