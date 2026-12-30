"""Direct extra calibration on matched launchers' two receiving screens."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
OLD = run_path(str(HERE.parent / "acquire.py"))
A = OLD["A"]


def main(record):
    rows = R["pairs"](R["geometry"]())
    previous = R["load"](HERE.parent / "bids.json.gz")
    result = {}
    for key, bids in previous.items():
        level, seed = map(int, key.split("/"))
        mesh = A["prepare"](level, seed=seed)
        stock = np.zeros_like(mesh.stock)
        stock[list(A["layers"](mesh))] = 1
        cold = A["Settlement"](
            replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
        ).advance()
        needs = {}
        for (k, s, q, _, _), r in rows.items():
            if k != key or not r["near"] or not r["launch_fixed"]:
                continue
            for arm in ("blank", f"{s}/{q}"):
                for stage in ("through", "shell"):
                    for pair in r["stages"][stage]:
                        assert pair
                        for u in pair:
                            for budget in (24, 96):
                                if f"{u}/{budget}" not in bids["ruler"][arm]:
                                    needs.setdefault(arm, set()).add((u, budget))
        extra = {}
        seen = set()
        for arm, jobs in needs.items():
            bank = (
                cold
                if arm == "blank"
                else OLD["F"]["shot"](cold, *map(int, arm.split("/")))[0]
            )
            for u, k in sorted(jobs):
                fresh = OLD["purchase"](bank, u, k)
                extra.setdefault(arm, {})[f"{u}/{k}"] = fresh
                seen.update(map(int, fresh))
        result[key] = dict(
            sink=mesh.sink,
            roster={
                str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in seen
            },
            ruler=extra,
        )
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    f = HERE / "purchases.json.gz"
    if record:
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
    print(
        "Native additional columns",
        sum(len(v) for p in result.values() for v in p["ruler"].values()),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    main(bool(sys.argv[1:]))
