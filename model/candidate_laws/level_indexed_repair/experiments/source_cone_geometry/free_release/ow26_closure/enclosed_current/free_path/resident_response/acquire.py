"""Acquire matched source histories and ordinary one-unit free flights."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
PREP = run_path(str(HERE.parent / "retained_grant/acquire.py"))
LAB = PREP["LAB"]
pay = PREP["pay"]
shot = PREP["FLIGHTS"]["shot"]


def acquire():
    cases = json.loads((HERE / "forecast.json").read_text())
    original = F["OLD"]["archive"]("calibration")
    preloaded = F["OLD"]["archive"]("held")
    result = {}
    for key, case in cases.items():
        if "excluded" in case:
            continue
        level, seed, k = map(int, key.split("/"))
        panel = f"{level}/{seed}"
        preparation, stored = original[panel], preloaded[panel]
        source = preparation["src"][0]
        buyer, t = case["payer"], case["matched_payer"]
        old = f"{buyer}/{k}"
        mesh = LAB["prepare"](level, seed=seed)
        stock = mesh.active.astype(np.int32)
        stock[preparation["src"]] = 0
        bank = LAB["Settlement"](replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))).advance()
        filled, opening = pay(bank, source, 1)
        assert opening == stored["opening"][0]
        treatment, incoming = pay(filled, buyer, k)
        assert incoming == stored[old][0]
        base, quiet = pay(bank, buyer, k)
        assert quiet == preparation[old][0]
        control, suffix = pay(base, t, 1)
        result[key] = dict(suffix=suffix, prices={}, flights={})
        for arm, state in (("control", control), ("source", treatment)):
            prices = {str(u): shot(state, u, 1, first=True)[1] for u in (source, t)}
            result[key]["prices"][arm] = prices
            for _, _, u, *_ in case["launches"]:
                after, paid = pay(state, u, 1)
                assert paid[3] == shot(state, u, 1, reverse=True)[1]
                followup = shot(after, source, 1, first=True)[1]
                result[key]["flights"].setdefault(str(u), {})[arm] = [paid, followup]
        print(key, len(result[key]["flights"]), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create the archive.")
    path = HERE / "books.json.gz"
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
