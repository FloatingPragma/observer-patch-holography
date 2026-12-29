"""Read a marked collector ticket on two inputs, with a paid local close."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path
import argparse
import gzip
import json


HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[4] / "experiments/particle_identification/photon/exchange"
NUMBER = run_path(str(EXCHANGE / "number/acquire.py"))
LAB = NUMBER["LAB"]
CLOSER = 1394
RECEIVER = 1301


def take(radius, device, opening, first_mark, second_mark):
    mesh, loc, near = LAB["instrument"](radius, device, opening, "A", "00")
    mask = mesh.mask.copy() * 0
    a, b = (loc[u] for u in LAB["SOURCES"])
    mask[a], mask[b] = first_mark, second_mark
    bank = LAB["reserve"](
        LAB["Settlement"](replace(mesh, mask=mask)), {a: 1, b: 1, loc[CLOSER]: 6}
    )
    LAB["advance_reserved"](bank, [a, b])
    assert bank.settled and bank.stock[mesh.sink] == 2
    science = LAB["words"](bank, loc, near)
    LAB["advance_reserved"](bank, {loc[CLOSER]: 6}, limit=0)
    NUMBER["MOUNT"](bank, [loc[CLOSER]] * 6)
    closed = LAB["words"](bank, loc, near)
    assert len(closed[str(RECEIVER)]) == len(science[str(RECEIVER)]) + 4
    return closed, {k: near[int(k)] for k in closed}


def run(radius):
    shots, doors = {}, {}
    for device, opening, x, y in product(
        ("primary", "held"), LAB["WORDS"], (1, 2), (1, 2)
    ):
        key = f"{device}/{opening}/{x}{y}"
        shots[key], local = take(radius, device, opening, x, y)
        doors.update(local)
    return dict(shots=shots, doors=doors)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    a = run(12)
    assert a == run(13)
    raw = json.dumps(a, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("32 locally closed two-source trials agree on both physical collars.")
