"""Check both deliveries and the two parents in a local replay."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys
import numpy as np
from ..unison import observer
from ..unison_loom.circuit_work.release import load, PIN
from .carrier import need
from .law import ARMS
from .measure import analyze, field


def run(root):
    base = []
    for parent in ("spindle", "loom"):
        folder = root / parent
        buf = (folder / "manifest.json").read_bytes()
        totals = {arm: Counter() for arm in ARMS}
        manifest = json.loads(buf)
        need(
            manifest["kernel"] == PIN
            and manifest["law"] == f"Unison Balance on {parent}",
            "settings",
        )
        expected = {1: (6092, 7092), 2: (34193, 35193, 36193, 37193)}[manifest["level"]]
        need(
            [(r["seed"], r["arm"]) for r in manifest["releases"]]
            == [(s, a) for s in expected for a in ARMS],
            "panel",
        )
        for row in manifest["releases"]:
            key = f"{row['seed']}-{row['arm']}"
            path = folder / key
            need(
                row["files"]
                == {p.name: sha256(p.read_bytes()).hexdigest() for p in path.iterdir()},
                "archive",
            )
            sample = load(path)
            need(
                (sample[0]["level"], sample[0]["seed"])
                == (manifest["level"], row["seed"]),
                "booking",
            )
            info, table, _, receipt = observer.delivered(
                *sample, who=0, corner_bundle=True
            )
            last = observer.delivered(
                *sample, who=len(info["faces"]) - 1, corner_bundle=True
            )[-1]
            need(
                [receipt, last] == row["receipts"]
                and receipt["active_sha256"] == last["active_sha256"],
                "delivery",
            )
            stats = analyze(info, table)
            stats.update(field(info, table))
            totals[row["arm"]].update(stats)
            print(
                parent,
                key,
                info["passes"],
                stats["resolved"],
                round(stats["fair_analog"], 4),
                round(stats["fair_move"], 4),
            )
        if base:
            need(base[-1] == totals, "control")
        else:
            for k, v in totals.items():
                print(k, dict(v))
        base.append(totals)
        print(parent, sha256(buf).hexdigest(), flush=True)
    (root.parent / (root.name + "_counts.json")).write_text(
        json.dumps(totals, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    print("Unison Balance. The final law remains open.")
    for name in sys.argv[1:]:
        run(Path(name))
