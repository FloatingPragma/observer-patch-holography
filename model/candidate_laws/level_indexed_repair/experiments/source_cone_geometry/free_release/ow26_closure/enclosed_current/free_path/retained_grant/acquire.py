"""Acquire two independent funding orders on the original bounded and complete screens."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FLIGHTS = run_path(str(HERE.parent / "acquire.py"))
LAB = FLIGHTS["A"]
BUDGETS = (1, 8, 32, 128, 512)


def pay(parent, home, dose):
    version = int(parent.credit[home] + parent.debit[home])
    child, books = FLIGHTS["shot"](parent, home, dose)
    assert child.funding_log[home, version][-1] == dose and child.settled
    return child, [home, dose, version, books]


def panel(level, seed, held):
    mesh = LAB["prepare"](level, seed=seed)
    depths = LAB["layers"](mesh)
    src = [0, min(map(int, mesh.near[0]))]
    buyers = [min(u for u, d in depths.items() if d == k) for k in (2, 3)]
    assert len(set(src + buyers)) == 4
    stock = mesh.active.astype(np.int32)
    stock[src] = 0
    bank = LAB["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert bank.settled and not bank.debit.any()
    filled = {s: pay(bank, s, 1) for s in src}
    assert all(not record[3] for _, record in filled.values())
    result = {}
    if held:
        result["opening"] = [filled[s][1] for s in src]
        result["controls"] = [pay(filled[s][0], s, 1)[1] for s in src]
    else:
        result.update(
            src=src,
            buyers=buyers,
            sink=mesh.sink,
            roster={
                str(u): [
                    mesh.near[u].tolist(),
                    mesh.priority[u].tolist(),
                    str(2 * mesh.names[u // 2] + u % 2),
                ]
                for u in map(int, np.flatnonzero(mesh.active))
            },
        )
    for buyer in buyers:
        for dose in BUDGETS:
            key = f"{buyer}/{dose}"
            if held:
                result[key] = [pay(filled[s][0], buyer, dose)[1] for s in src]
            else:
                after, probe = pay(bank, buyer, dose)
                result[key] = [probe, *(pay(after, s, 1)[1] for s in src)]
    if held and level == 202 and seed == 2026:
        at = filled[0][0]
        split = []
        for count in (128, 384):
            at, books = pay(at, buyers[0], count)
            split.append(books)
        result["split"] = split
    return result


def main():
    args = sys.argv[1:]
    if (
        not __debug__
        or len(args) not in (1, 2)
        or args[0] not in ("calibration", "held")
        or args[1:] not in ([], ["--record"])
    ):
        raise SystemExit(
            "Choose calibration or held. Optional --record creates the archive."
        )
    if args[0] == "held":
        assert (HERE / "forecast.json").is_file()
    path = HERE / (args[0] + ".json.gz")
    data = {}
    for level in (2, 3, 202):
        for seed in (1477, 2026):
            data[f"{level}/{seed}"] = panel(level, seed, args[0] == "held")
            print(level, seed, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if args[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Receipt books verified", path.name)


if __name__ == "__main__":
    main()
