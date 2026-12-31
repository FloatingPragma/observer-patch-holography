"""Settle every registered intervention with the reference kernel."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MOTOR = run_path(str(HERE.parent / "motor.py"))
LAB = MOTOR["LAB"]
A = MOTOR["A"]
PRE = run_path(str(HERE / "predict.py"))
shot = LAB["LAB"]["shot"]


def opening(key):
    level, seed = map(int, key.split("/"))
    mesh = A["prepare"](level, seed=seed)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    updated = LAB["replace"](mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    return A["Settlement"](updated).advance()


def run(base, source, plan, reverse):
    start, receipts = shot(base, source, 96, reverse=reverse)
    assert receipts == PRE["setup"](PRE["KEY"], source, 96)[0]
    results = {}
    for h in plan["paths"]:
        prepared, prior = shot(start, int(h), 1, reverse=reverse)
        cleared, flight = shot(prepared, 2, 1, reverse=reverse)
        assert prepared.settled and cleared.settled
        row = {"purchase": prior, "release": flight}
        if int(h) in plan["timed"]:
            for name, trigger in (("alone", 0), ("timed", 11)):
                row[name] = MOTOR["release"](prepared, 1, trigger, reverse, 270, 0)
        results[h] = row
    return {"source": receipts, "trials": results}


def save(file, result, record):
    if record:
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        with file.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert PRE["load"](file) == result
    print(file.name, sha256(file.read_bytes()).hexdigest())


def main(record):
    base = opening(PRE["KEY"])
    forecasts = json.loads((HERE / "forecast.json").read_bytes())
    result = {}
    for s, plan in forecasts.items():
        result[s] = run(base, int(s), plan, False)
        assert result[s] == run(base, int(s), plan, True)
        print(s, len(result[s]["trials"]), "ordinary releases", len(plan["timed"]), "clock pairs")
    save(HERE / "books.json.gz", result, record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    main(bool(sys.argv[1:]))
