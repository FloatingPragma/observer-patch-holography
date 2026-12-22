"""Extract verified reports only after checking the complete runs at both ends."""

import json
from pathlib import Path
import sys
import numpy as np
from ...unison_loom import reader
from . import run

HERE = run.HERE
ROOT = HERE / "packet"
RING = (128, 131, 130, 281, 283, 280)
FRESH = HERE / "fresh"
FILES = ("home.json", "reports.npz")


def aperture(chart, homes=RING):
    corners = np.unique(np.asarray(chart["faces"])[list(homes)])
    edges = np.flatnonzero(np.isin(reader.layout(chart).pair, homes).any(axis=1))
    return corners, edges


def extract(chart, tape):
    c, e = aperture(chart)
    return dict(
        lo=tape["lo"][:1],
        hi=tape["hi"][:1],
        close=tape["close"][12, [222, 224, 358]],
        higher=tape["lo"] > tape["hi"],
        local_lo=tape["lo"][: run.LAST, e],
        local_hi=tape["hi"][: run.LAST, e],
        local_rate=tape["rate"][: run.LAST, c],
    )


def export(root, dest, fresh=False):
    dest.mkdir(exist_ok=False, parents=True)
    meta = {}
    manifest = root / "manifest.json"
    (dest / "manifest.json").write_bytes(manifest.read_bytes())
    for key in run.FRESH if fresh else run.KEYS:
        chart, tape, hands = run.receive(root, key, 281)
        for home in (53, 0, 319):
            info, observed, signs = run.receive(root, key, home)
            if chart != info or tape.keys() != observed.keys():
                raise ValueError("different deliveries")
            for k in tape:
                np.testing.assert_array_equal(tape[k], observed[k], strict=True)
            np.testing.assert_array_equal(hands, signs, strict=True)
        folder = dest / key
        folder.mkdir()
        (folder / "home.json").write_text(
            json.dumps(chart, sort_keys=True, separators=(",", ":")) + "\n"
        )
        np.savez_compressed(
            folder / "reports.npz",
            **(
                extract(chart, tape)
                if fresh
                else {k: tape[k][: run.LAST] for k in ("lo", "hi", "rate", "close")}
            ),
            lab=tape["lab"],
            hands=hands,
        )
        meta[key] = {f: run.digest(folder / f) for f in FILES}
    pin = dict(full=run.digest(manifest), cases=meta)
    (dest / "hashes.json").write_text(json.dumps(pin, indent=1) + "\n")


def receive(key, root=None):
    fresh = key in run.FRESH
    if root is None:
        root = FRESH if fresh else ROOT
    manifest = root / "manifest.json"
    meta = json.loads(manifest.read_bytes())
    pin = json.loads((root / "hashes.json").read_bytes())
    if (
        run.digest(manifest) != pin["full"]
        or any(meta[k] != v for k, v in run.metadata(fresh).items())
        or tuple(meta["cases"]) != (run.FRESH if fresh else run.KEYS)
    ):
        raise ValueError("changed experiment")
    folder = root / key
    if pin["cases"][key] != {f: run.digest(folder / f) for f in FILES}:
        raise ValueError("observations changed")
    chart = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "reports.npz") as data:
        tape = dict(data)
    hands = tape.pop("hands")
    row = meta["cases"][key]
    seals = row["seals"]
    if (
        "seed" in chart
        or "prepared" in chart
        or row["writes"] != chart["passes"]
        or row["strict"] != chart["strict_repairs"]
        or tuple(s["receiver"] for s in seals) != run.RECEIVERS
        or len({s["active_sha256"] for s in seals}) != 1
        or any(s["last_repair"] != row["writes"] for s in seals)
    ):
        raise ValueError("wrong delivery")
    return chart, tape, hands


if __name__ == "__main__":
    export(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:] == ["--fresh"])
