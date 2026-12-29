"""Change the source while preserving the optical guide and all downstream settings."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PHASE = run_path(str(HERE / "phase.py"))
DRIVE, LAB, JOINT = (PHASE[k] for k in ("DRIVE", "LAB", "JOINT"))
A, N, Z = (PHASE[k] for k in ("A", "N", "Z"))
CROSS = run_path(str(HERE / "cross_phase.py"))


def take(width):
    origins = {}
    for turn in (1, -1):
        mesh, ids, _ = DRIVE["mount"](width, turn, "flight", "V-first")
        cold = LAB["SP"]["Settlement"](mesh).advance()
        assert cold.settled and not LAB["book"](cold)
        guide = LAB["guide"]
        for u in (guide[0], *guide[-6:]):
            funds = [ids[A]] * 3 + [ids[N]] * 5
            bank = LAB["reserve"](cold, [ids[u]] + funds)
            LAB["admit"](bank, [ids[u]])
            before = LAB["book"](bank)
            route = DRIVE["READ"]["path_of"](before, u)
            raw = DRIVE["EXP"]["RIG"]["serialize"](before, route)
            cuts = {}
            LAB["admit"](bank, funds, limit=0)
            while not bank.settled:
                bank.advance(limit=1)
                if "second" not in cuts and bank.credit[ids[Z]] == 2:
                    assert bank.debit[ids[Z]] == 0
                    cuts["second"] = PHASE["readout"](bank, ids)
            cuts["final"] = PHASE["readout"](bank, ids)
            origins[f"{turn}/{u}"] = [
                raw,
                JOINT["words_since"](bank, ids, before),
                cuts,
            ]
    return {"origins": origins, "crossed": CROSS["take"](width, PHASE["readout"])}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "phase_controls.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Matched both collars on seven substitute origins and six crossed source controls."
    )
