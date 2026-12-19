"""New hand draws, preserving all appointments, offers and link measurements."""

import json
from pathlib import Path
import sys
import numpy as np
from . import prepare, read, remote, repeat
from .. import law

HERE = prepare.HERE
TREATMENTS = {
    f"{seed}-{arm}-{i:02d}": (seed, arm, j, i, 0, 21)
    for arm, j in (("pp", 15831), ("pm", 15832))
    for seed in prepare.HELD
    for i in range(1, 65)
}


def pin():
    return dict(
        **prepare.pin(),
        settings=prepare.digest(read.ROOT / "manifest.json"),
        selection=prepare.digest(HERE / "REMOTE_PLAN.md"),
        locked=prepare.digest(HERE / "remote.json"),
    )


def counts(path, root=None):
    meta = json.loads(path.read_bytes())
    if any(meta[k] != v for k, v in pin().items()) or list(meta["cases"]) != list(
        TREATMENTS
    ):
        raise ValueError("changed treatment")
    # Different trials can have identical active answers. Audit the assigned
    # streams and the complete versions, including private seal readings.
    if len({(s, j, i) for s, _, j, i, _, _ in TREATMENTS.values()}) != len(TREATMENTS):
        raise ValueError("reused hand stream")
    seen = set()
    counts = {a: [0] * 8 for a in remote.ARMS}
    for key, record in meta["cases"].items():
        seed, arm, _, _, _, _ = TREATMENTS[key]
        if record["file"] in seen or abs(record["sign"]) != 1:
            raise ValueError("repeated version archive or missing sign")
        seen.add(record["file"])
        if root is not None:
            f = root / (key + ".npz")
            pinned = read.ROOT / f"{seed}-{arm}"
            if prepare.digest(f) != record["file"]:
                raise ValueError("changed version file")
            with np.load(f) as a, np.load(pinned / "pass.npz") as b:
                sample = (
                    json.loads((pinned / "home.json").read_bytes()),
                    dict(b),
                    dict(a),
                )
            law.audit(*sample)
            for i, home in ((0, 0), (2, 79)):
                _, _, answers, seal = law.deliver(*sample, home)
                if (
                    answers[20, 0],
                    seal["active_sha256"],
                    seal["local_sha256"],
                    seal["seal"],
                ) != (
                    record["sign"],
                    record["active"],
                    record["local"][i],
                    record["end"][i],
                ):
                    raise ValueError("seal or answer")
        counts[arm][prepare.HELD.index(seed)] += int(record["sign"] == 1)
    return counts


if __name__ == "__main__":
    if sys.argv[1] == "run":
        repeat.generate(Path(sys.argv[2]), Path(sys.argv[3]), TREATMENTS, pin())
    else:
        root = Path(sys.argv[1])
        print(counts(root / "manifest.json", root))
