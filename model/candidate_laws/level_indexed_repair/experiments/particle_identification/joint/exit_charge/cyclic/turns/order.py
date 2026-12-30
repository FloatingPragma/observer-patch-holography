"""Continuations from the recorded W release on the two physical collars."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "flight.py"))
SOURCE = LAB["LAB"]
PREFIX = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))


def record():
    runs = {}
    for key, archive in PREFIX["data"].items():
        w, sense = map(int, key.split("/"))
        bank, ids, source = SOURCE["TRAP"]["mounted"](w, sense, "flight", LAB["X"])
        assert json.loads(json.dumps(source)) == archive["source"]
        runs[key] = {}
        for letters in product("UV", repeat=7):
            if letters.count("U") != 3:
                continue
            word = "".join(letters)
            script = "A" + "".join("AB" if c == "U" else "BA" for c in word)
            modes = ("pass", "A") if word in ("UVVUUVV", "VUUVUVV") else ("pass",)
            for mode in modes:
                prior, row = LAB["run"](bank, ids, "A", "A", mode, tail=script)
                assert json.loads(json.dumps(prior)) == archive["shots"]["A/A/" + mode]
                runs[key][word + "/" + mode] = row
        print("Checked", key, len(runs[key]), flush=True)
    return runs


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(record(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "order.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Continuing paid turns verified.")
