"""Record the outside observer whose credit advances after each single paid input."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
engine = run_path(str(HERE.parent / "acquire.py"))
reader = run_path(str(HERE / "read.py"))
P = engine["P"]


def timed(mount, doors, recipe, pocket):
    mesh = mount.mesh
    hand = np.zeros_like(mesh.hand)
    hand[mount.working] = doors
    bank = P.Settlement(replace(mesh, hand=hand)).advance()
    capacity = np.zeros(mesh.sink + 1, dtype=np.int64)
    capacity[list(mount.all.values())] = 2**17
    bank.start = np.r_[np.int64(0), capacity.cumsum()]
    bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
    view = engine["View"](*(getattr(bank, k).ctypes.data for k in engine["FIELDS"]))
    run = engine["native"]().advance
    receivers = [mount.all[u] for u in pocket]
    inputs = [mount.all[mount.sites[k]] for k in recipe]
    arrivals = bytearray()
    for _ in range(2000):
        for i in inputs:
            previous = bank.credit[receivers].copy()
            bank.stock[i] += 1
            bank.progress[1] = 0
            err = run(
                ctypes.byref(view), mesh.sink, mesh.bea, bank.front.shape[1], 0, -1
            )
            assert err == 0 and bank.settled
            fresh = bank.credit[receivers] - previous
            (hit,) = np.flatnonzero(fresh)
            assert fresh[hit] == 1 and bank.stock[receivers].tolist() == fresh.tolist()
            arrivals.append(int(hit))
            bank.stock[receivers[hit]] = 0
        if bank.hand[mount.working].tolist() == doors:
            break
    else:
        raise RuntimeError("No return within the eight-worker acquisition limit")
    assert np.array_equal(bank.stock, mesh.stock)
    books = {str(u): bank.words(i).tobytes().hex() for u, i in mount.all.items()}
    return arrivals.hex(), books


def acquire():
    past = engine["old"]["r"]["load"](HERE.parents[2] / "books.json.gz")
    original = reader["load"](HERE.parent / "books.json.gz")
    results = {}
    for mode, key in (("pulse", "eight"), ("opposite", "opposite")):
        mount = engine["Mount"](False, mode, past)
        old = original[key]
        _, ready, _ = mount.trial(mount.start, "CWMJKLRT", commission=True)
        pocket = reader["pockets"](old)
        timed_data, new = {}, {}
        for label, recipe in reader["menu"](old).items():
            ticks, books = timed(mount, ready, recipe, pocket)
            timed_data[label] = ticks
            if label in old["shots"]:
                assert old["shots"][label]["books"] == books
            else:
                new[label] = dict(
                    recipe=recipe,
                    repetitions=len(bytes.fromhex(ticks)) // len(recipe),
                    books=books,
                )
        results[key] = {"arrivals": timed_data, "additional": new}
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "flights.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Both native priorities reproduce every collector clock and archived payment."
    )
