"""Record single-surplus flights through the same geometric turn repeatedly."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "design.py"))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402


def acquire():
    base, turn, flags, cycles = LAB["design"]()
    stars = LAB["PRIOR"]["PRIOR"]["group_and_stars"]()[2]
    check = {}
    for pole, segment, ring in cycles:
        stride = len(segment) - 1
        for epoch in range(5):
            check[ring[epoch * stride]] = pole
            pole = turn[pole]
    assert set(flags) <= check.keys()
    roster, cases = {}, {}
    for mode in (
        "forward",
        "backward",
        "empty",
        "0/1",
        "11/1",
        "0/all",
        "11/all",
        "all/1",
    ):
        points = sorted(check) if mode == "forward" else flags
        step = -1 if mode == "backward" else 1
        ready, common = np.zeros_like(base.hand), np.zeros_like(base.stock)
        for pole, segment, ring in cycles:
            for i, h in enumerate(ring):
                neighbor = ring[(i + step) % len(ring)]
                for lane in range(2):
                    u = 2 * h + lane
                    ready[u] = base.near[u].tolist().index(2 * neighbor + 1 - lane)
                    common[u] = 1
        if "/" in mode:
            odd, even = mode.split("/")
            for h, pole in check.items():
                for lane, aperture in enumerate((even, odd)):
                    common[2 * h + lane] = int(
                        aperture == "all" or pole in stars[int(aperture)]
                    )
            points = [flags[v] for v in sorted(stars[1])]
        for h in points:
            for lane in range(2) if mode == "forward" else (0,):
                u = 2 * h + lane
                stock = common.copy()
                if mode == "empty":
                    ring = next(r for _, _, r in cycles if h in r)
                    dest = ring[(ring.index(h) + len(ring) // 5) % len(ring)]
                    stock[2 * dest + 1 - lane] = 0
                cold = Settlement(
                    replace(
                        base, hand=ready, stock=stock, mask=np.zeros_like(base.mask)
                    )
                ).advance()
                assert cold.settled and not (cold.credit + cold.debit).any()
                assert cold.stock[u] == 1
                trial = reserve(cold, [u])
                advance_reserved(trial, [u])
                assert trial.settled and not trial.stock[base.sink]
                pages = {}
                for j in map(int, np.flatnonzero(trial.credit + trial.debit)):
                    roster[j] = [base.near[j].tolist(), base.priority[j].tolist()]
                    pages[j] = trial.words(j).tobytes().hex()
                cases[f"{mode}/{u}"] = pages
    return dict(cycles=cycles, flags=flags, turn=turn, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("The continuing four-orbit guide and both mounted filters reproduce.")
