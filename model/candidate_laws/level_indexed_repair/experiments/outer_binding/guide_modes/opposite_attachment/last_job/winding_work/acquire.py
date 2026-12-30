"""Buy the six jobs on copied cuts of an ordinary free release."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
WORDS = LAB["PAY"]["words"]
FORECAST = json.loads((HERE / "forecast.json").read_text())
SELLERS = sorted({u for face in FORECAST["faces"] for u in face})


def acquire_one(dose, reverse):
    bank, _, _ = LAB["prepared"](202, dose)
    opening = WORDS(bank)
    before = bank.credit + bank.debit
    last_receipt = int(bank.credit[419])
    receipts = 0
    cuts = {}

    def quote(name):
        # Every seller starts on a separate restored copy so simultaneous
        # purchases cannot fund another seller's measurement.
        cuts[name] = {
            "clock_419": bank.words(419)[before[419] :].tobytes().hex(),
            "sales": {str(u): LAB["buy"](bank, u, 6) for u in SELLERS},
        }

    quote("opening")
    while not bank.settled:
        bank.advance(limit=1, reverse=reverse)
        current = int(bank.credit[419])
        if current != last_receipt:
            assert current == last_receipt + 1
            last_receipt = current
            receipts += 1
            quote(f"receipt_{receipts}")
    quote("settled")
    return {"preparation": opening, "release": WORDS(bank, before), "cuts": cuts}


def collect():
    mesh, source, buyer = LAB["F"]["opening"](202)
    residents = np.flatnonzero(mesh.stock).tolist()
    roster = set(residents) | set(SELLERS) | {source, buyer, 419}
    cases = {}
    for key in FORECAST["doses"]:
        trial = acquire_one(int(key), False)
        assert acquire_one(int(key), True) == trial, (key, "enumeration")
        cases[key] = trial
        roster.update(map(int, trial["preparation"]))
        roster.update(map(int, trial["release"]))
        for cut in trial["cuts"].values():
            for sale in cut["sales"].values():
                roster.update(map(int, sale["books"]))
        print(
            "Both enumerations agree on the signed free flight and all sales:",
            key,
            flush=True,
        )
    return {
        "buyer": buyer,
        "source": source,
        "sink": mesh.sink,
        "residents": residents,
        "chart": {
            str(u): [
                mesh.near[u].tolist(),
                mesh.priority[u].tolist(),
                int(mesh.hand[u]),
            ]
            for u in sorted(roster)
        },
        "cases": cases,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Run with assertions. Use --record only for first acquisition."
        )
    path = HERE / "sales.json.gz"
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("The six native preparations reproduce the complete archive.")
