from pathlib import Path
import sys
import json
from hashlib import sha256
import numpy as np
from ...unison import observer
from ...unison_loom.circuit_work.release import collider, compare, save, load, PIN
from ..release import trial
from .probe import Apparatus, N, CYCLES, require

PANELS = {
    "pilot": [(1, 6092), (1, 7092)],
    "live": [(1, 58192), (1, 59192), (2, 58193), (2, 59193)],
}


def run(root, ldc, panel):
    root.mkdir()
    with collider(ldc) as service:
        for name in ("spindle", "loom"):
            dest = root / name
            dest.mkdir()
            manifest = dict(
                law="Unison Pressure with Ramsey probes",
                hand=name,
                kernel=PIN,
                numpy=np.__version__,
                releases=[],
                shots=N,
                cycles=CYCLES,
            )
            for level, seed in PANELS[panel]:
                label = f"L{level}-{seed}"
                sample = trial(
                    name,
                    level,
                    seed,
                    0,
                    True,
                    service,
                    instrument=Apparatus(name, seed),
                )
                check = trial(
                    name,
                    level,
                    seed,
                    0,
                    True,
                    reverse=True,
                    instrument=Apparatus(name, seed),
                )
                compare(sample, check, hands=True)
                del check
                sha = save(sample, dest / label)
                archived = load(dest / label)
                compare(sample, archived, hands=True)
                receipts = [
                    observer.delivered(*archived, who=person, corner_bundle=True)[-1]
                    for person in (0, len(sample[0]["faces"]) - 1)
                ]
                require(
                    receipts[0]["active_sha256"] == receipts[1]["active_sha256"],
                    "two deliveries",
                )
                manifest["releases"].append(
                    dict(name=label, files=sha, receipts=receipts)
                )
                print(
                    name,
                    label,
                    sample[0]["passes"],
                    sample[0]["strict_repairs"],
                    receipts[0]["active_sha256"],
                    flush=True,
                )
                del sample, archived
            out = dest / "manifest.json"
            out.write_text(
                json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
            )
            print(sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    print("Unison Pressure with Ramsey probes. The final law remains open.")
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
