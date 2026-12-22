"""Reproduce the Unison Balance panel. The final law remains open."""

from pathlib import Path
from hashlib import sha256
import sys
import json
import numpy as np
from ..unison import observer
from ..unison_loom.circuit_work.release import load, save, compare, collider, PIN
from .law import trial, ARMS
from .carrier import need


def run(root, ld, level, seeds):
    root.mkdir()
    with collider(ld) as server:
        for name in ("spindle", "loom"):
            target = root / name
            target.mkdir()
            entries = []
            for seed in seeds:
                for arm in ARMS:
                    sample = trial(name, level, seed, arm, server)
                    replay = trial(name, level, seed, arm, reverse=True)
                    compare(sample, replay, hands=True)
                    path = target / f"{seed}-{arm}"
                    files = save(sample, path)
                    reread = load(path)
                    compare(sample, reread, hands=True)
                    receipts = [
                        observer.delivered(*reread, who=person, corner_bundle=True)[-1]
                        for person in (0, len(sample[0]["faces"]) - 1)
                    ]
                    need(
                        receipts[0]["active_sha256"] == receipts[1]["active_sha256"],
                        "consensus",
                    )
                    entries.append(
                        dict(seed=seed, arm=arm, files=files, receipts=receipts)
                    )
                    print(
                        name,
                        seed,
                        arm,
                        sample[0]["passes"],
                        receipts[0]["active_sha256"],
                        flush=True,
                    )
            data = dict(
                law=f"Unison Balance on {name}",
                level=level,
                kernel=PIN,
                numpy=np.__version__,
                releases=entries,
            )
            f = target / "manifest.json"
            f.write_text(
                json.dumps(data, indent=2, allow_nan=False) + "\n",
                encoding="utf-8",
                newline="\n",
            )
            print(sha256(f.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    print("Unison Balance. The final law remains open.")
    root, ld = map(Path, sys.argv[1:])
    root.mkdir()
    run(root / "pilot", ld, 1, (6092, 7092))
    run(root / "live", ld, 2, (34193, 35193, 36193, 37193))
