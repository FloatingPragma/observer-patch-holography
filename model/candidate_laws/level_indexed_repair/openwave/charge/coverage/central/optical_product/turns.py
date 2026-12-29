"""Restore an adjacent worker and test two alternative ways of drawing the boundary."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "acquire.py"))
LAB, DRIVE, EXP, PHASE = (ACQ[k] for k in ("LAB", "DRIVE", "EXP", "PHASE"))
B, D, W, SITES = (ACQ[k] for k in ("B", "D", "W", "SITES"))
X = 32676889


def take(width):
    cold, ids, *_ = DRIVE["prepare"](width, 1, "blank", "V-first")
    data = {}
    for name, u in (("B", B), ("X", X)):
        v = ids[u]
        bank = LAB["reserve"](cold, [v] * 4)
        first = EXP["assay"](bank, ids, u)
        if name == "X":
            LAB["admit"](bank, [v], limit=0)
        opening = EXP["assay"](bank, ids, u)
        LAB["admit"](bank, [v] * 3, limit=0)
        paid = []
        for _ in range(3):
            door, ticket = LAB["paid"](bank, ids, u)
            w = LAB["peers"](u)[door]
            paid.append([door, ticket, int(bank.credit[ids[w]])])
        final = EXP["assay"](bank, ids, u)
        assert opening == final
        rows = {}
        for a in range(3 if name == "B" else 1):
            for b in range(3 if name == "B" else 1):
                rows[f"{a}/{b}"] = {
                    mode: PHASE["readout"](
                        bank,
                        ids,
                        [D] * a + [W] * b,
                        path=SITES,
                        pattern=(source,),
                        warm=0,
                        period=105,
                    )
                    for mode, source in (("W", W), ("D", D))
                }
        data[name] = dict(
            first=first, opening=opening, paid=paid, final=final, books=rows
        )
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "turns.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Both adjacent turns agree on both collars.")
