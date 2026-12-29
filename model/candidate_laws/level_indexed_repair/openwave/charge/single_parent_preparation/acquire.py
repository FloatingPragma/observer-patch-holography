"""Release one grant from either of a common parent's first two outlets."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
BASE = (
    LAW
    / "experiments/particle_identification/joint/exit_charge/return_clock/two_products/crossover"
)
LAB = runpy.run_path(str(BASE / "acquire.py"))
RING, RIM, S, MOUNT = (LAB[k] for k in ("RING", "RIM", "S", "LAB"))
SOURCE = RING[2]


def first_job(bank, ids, stop):
    """Buy one witnessed job at an otherwise held catcher, on a separate copy."""
    worker = ids[stop]
    probe = S.reserve(bank, [worker, worker])
    start = LAB["NATIVE"]["counts"](probe)
    for price in range(3):
        result = LAB["NATIVE"]["mounted"](probe, [worker])
        if result == 0:
            return [price, LAB["NATIVE"]["delta"](probe, start)]
        assert result == 8 and price < 2
        S.advance_reserved(probe, [worker], limit=0)
    raise AssertionError("two grants failed to buy one job")


def acquire(width):
    mesh, ids, stock = MOUNT["apparatus"](width)
    sites = RING + RIM
    local = [ids[u] for u in sites]
    assert not set(local).intersection((0, mesh.bea)) and not mesh.mask[local].any()
    with gzip.open(BASE / "books.json.gz", "rt") as f:
        originals = json.load(f)
    result = []
    for priority, group in enumerate(originals["groups"]):
        receive = mesh.priority
        if priority:
            receive = np.sort(mesh.near, axis=1)
            receive[receive == mesh.sink] = -1
        rows, prices = {}, {}
        for opening, joint in group["survey"].items():
            arms = {}
            for name, grants, door in (
                ("A", 1, 2),
                ("B", 1, 0),
                ("C", 1, 1),
                ("AB", 2, 2),
            ):
                hand = np.zeros_like(mesh.hand)
                hand[[ids[u] for u in RING]] = tuple(map(int, opening))
                hand[ids[SOURCE]] = door
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, priority=receive)
                ).advance()
                assert cold.settled and not (cold.debit + cold.credit).any()
                funds = [ids[SOURCE]] * grants
                bank = S.reserve(cold, funds)
                S.advance_reserved(bank, funds)
                assert bank.settled and bank.stock[mesh.sink] == 0
                assert not bank.page[local].any() and not bank.known[local].any()
                assert not bank.mask[local].any()
                words = {
                    str(u): bank.words(ids[u]).tobytes().hex()
                    for u in sites
                    if bank.debit[ids[u]] + bank.credit[ids[u]]
                }
                assert sum(len(bytes.fromhex(w)) for w in words.values()) == (
                    bank.debit.sum() + bank.credit.sum()
                )
                if opening == "222012":
                    prices[name] = first_job(bank, ids, RIM[3])
                if name == "AB":
                    assert words == {
                        str(u): "".join(c.get(str(u), "") for c in joint)
                        for u in sites
                        if any(str(u) in c for c in joint)
                    }
                else:
                    arms[name] = words
            rows[opening] = arms
        result.append(dict(rows=rows, prices=prices))
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "books.json.gz"
    if sys.argv[1:] and not destination.exists():
        with destination.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == raw
    print(
        "All 243 joint openings and all three single-grant source directions agree on two collars and both priorities."
    )
