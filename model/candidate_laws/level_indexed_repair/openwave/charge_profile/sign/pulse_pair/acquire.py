"""Pay each clock tick and report a held two-pulse comparison from the mounted pickup."""

import copy
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
REMOTE = HERE.parents[3] / "experiments/particle_identification/photon/resonance"
SECOND = runpy.run_path(str(REMOTE / "second/acquire.py"))
LAB = SECOND["LAB"]
D, DRIVE, PILOT = LAB["D"], LAB["DRIVE"], LAB["PILOT"]
SLOTS = (1, 7, 14)
CUTS = (6, 25, 99, 101, 399)
PRIMARY = ("000", "100", "010", "001", "110", "101", "011")


def collect(radius, step):
    cases, sites = {}, set()
    for source in ("blank", "flight", "replacement"):
        base, loc = LAB["prepare"](radius, source)
        funding = {loc(DRIVE): 9, loc(PILOT): 42}
        budgets = {**funding, loc(D): 7, **{loc(u): 4 for u in SECOND["CLOSERS"]}}
        start = LAB["reserve"](base, budgets)
        LAB["advance_reserved"](start, funding, limit=0)
        capture = SECOND["words"](start)
        for shutters in PRIMARY:
            if source != "blank" and shutters[0] != "1":
                continue
            live = copy.deepcopy(start)
            open_slots = {credit for credit, bit in zip(SLOTS, shutters) if bit == "1"}
            for credit in range(1 if source == "blank" else 2, 15):
                payer = DRIVE if credit in open_slots else PILOT
                LAB["permit"](live, [loc(payer)] * 3)
            assert int(live.credit[loc(D)]) == 14
            z, hits = LAB["reading"](live, loc(D), loc(DRIVE), step)
            assert hits == len(open_slots)
            row = {
                "capture": capture,
                "science": SECOND["words"](live),
                "work": SECOND["work"](live, loc),
                "power": {str(t): LAB["report"](live, loc, abs(z)**2 > t / 100) for t in CUTS},
                "erased25": LAB["report"](live, loc, hits > 1/4),
            }
            if shutters == "000":
                row["blankMillionth"] = LAB["report"](live, loc, abs(z)**2 > 1e-6)
                sites.update(row["blankMillionth"])
            cases[f"{source}/{shutters}"] = row
            for block in (row["science"], *row["work"].values(), *row["power"].values(), row["erased25"]):
                sites.update(block)
    return {"cases": cases, "rosters": {s: list(LAB["peers"](int(s))) for s in sites}}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Run with assertions enabled. --record creates the archive.")
    step = LAB["radial_step"]()[4]
    observations = collect(15, step)
    assert observations == collect(16, step)
    raw = json.dumps(observations, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as dst:
            dst.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("13 drives and 79 funded terminal threshold reports reproduced on both collars.")
