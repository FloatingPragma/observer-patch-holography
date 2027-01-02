"""Shorten the supply by one and two units at each inferred collector door."""

import argparse
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "collect.py"))
C = LAB["C"]
PAIRS = (*LAB["PAIRS"], (10, 33))


def collect(seed, flip, reverse, base, graph):
    bank, case = C["start"](seed, flip, reverse)
    assert case == base
    output = []
    for p in (7, 6):
        amount = [3+p*(3-len(row)) for row in graph]
        _, pulse = C["stage"](bank, amount, reverse, C["WORKERS"])
        readers = [LAB["paired"](seed, flip, reverse, base, [dict(grants=amount)], [pulse], *pair)
                   for pair in PAIRS]
        output.append(dict(seed=seed, flip=flip, pressure=p, pulses=[pulse], readers=readers))
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    bases = json.loads(lzma.decompress((HERE / "calibration.json.xz").read_bytes()))
    graph = json.loads(lzma.decompress((HERE / "forecast.json.xz").read_bytes()))["graph"]
    data = []
    for (seed, flip), base in zip(C["SETTINGS"], bases, strict=True):
        item = collect(seed, flip, False, base, graph)
        assert item == collect(seed, flip, True, base, graph)
        data.append(item)
        print(seed, flip, flush=True)
    C["save"]("pressure", data, args.record)
