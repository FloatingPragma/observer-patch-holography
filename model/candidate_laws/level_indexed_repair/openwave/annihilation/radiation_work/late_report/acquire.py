"""Deliver one post-clearance source report with ordinary service."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[3] / "experiments/particle_identification/photon/exchange"
LAB = runpy.run_path(str(EXCHANGE / "memory/native.py"))
A, B, MIXER = 1679, 1689, 1676
PASSAGE, PAYER, LISTENER = 1671, 1281, 7296
MASKS = {
    "distinct": {A: 1, B: 2, PASSAGE: 4},
    "swapped": {A: 2, B: 1, PASSAGE: 4},
    "no-passage": {A: 1, B: 2},
    "same-mark": {A: 1, B: 1, PASSAGE: 4},
    "at-payer": {A: 1, B: 2, PAYER: 4},
    "at-listener": {A: 1, B: 2, LISTENER: 4},
    "unmarked": {},
}
TIMINGS = (
    "together",
    "B-intake",
    "B-cleared",
    "A-intake",
    "A-cleared",
    "A-only",
    "B-only",
    "dark",
)


def ticket_sides(books):
    return {u: bytes(w % 8 for w in bytes.fromhex(t)).hex() for u, t in books.items()}


def discharge(radius, device, opening, marks, timing):
    mesh, loc, near = LAB["instrument"](radius, device, opening, "A", "00")
    mask = mesh.mask.copy() * 0
    for u, label in MASKS[marks].items():
        mask[loc[u]] = label
    cold = LAB["Settlement"](replace(mesh, mask=mask))
    sources = {"A-only": [A], "B-only": [B], "dark": []}.get(timing, [A, B])
    bank = LAB["reserve"](cold, [loc[u] for u in sources])
    admit = LAB["advance_reserved"]
    at_second = None
    if timing.endswith(("-cleared", "-intake")):
        first, second = (A, B) if timing.startswith("A") else (B, A)
        if timing.endswith("-cleared"):
            admit(bank, [loc[first]])
            assert bank.settled and bank.stock[mesh.sink] == 1
        else:
            admit(bank, [loc[first]], limit=0)
            while not bank.credit[loc[MIXER]]:
                assert not bank.settled
                bank.advance(1)
            assert bank.credit[loc[MIXER]] == 1 and bank.debit[loc[MIXER]] == 0
        at_second = LAB["words"](bank, loc, near)
        admit(bank, [loc[second]])
    else:
        admit(bank, [loc[u] for u in sources])
    assert bank.settled and bank.stock[mesh.sink] == len(sources)
    science = LAB["words"](bank, loc, near)
    modes = {
        "together": "same",
        "B-intake": "apart",
        "B-cleared": "clear",
        "A-only": "A",
        "B-only": "B",
    }
    if timing in modes:
        assert ticket_sides(science) == ticket_sides(
            LAB["archived"](device, opening, modes[timing])
        )
    assert all(bank.stock[i] == 1 for i in loc.values())
    return bank, loc, near, science, at_second


def query(bank, loc, near, science):
    reporter = loc[PAYER]
    branch = LAB["reserve"](bank, {reporter: 3})
    LAB["advance_reserved"](branch, {reporter: 3}, limit=0)
    while branch.debit[reporter] == bank.debit[reporter]:
        branch.advance(1)
    assert branch.debit[reporter] == bank.debit[reporter] + 3
    assert branch.credit[loc[LISTENER]] == bank.credit[loc[LISTENER]] + 1
    joined = LAB["words"](branch, loc, near)
    suffix = {
        u: t[len(science.get(u, "")) :]
        for u, t in joined.items()
        if len(t) > len(science.get(u, ""))
    }
    address = {i: u for u, i in loc.items()}
    originals = []
    for pair, packed in enumerate(branch.page[loc[LISTENER]]):
        if packed:
            credit, author = divmod(int(packed), 1 << 32)
            originals.append([pair, address[author - 1], credit])
    return suffix, originals


def acquire(radius):
    cases, doors = {}, {}
    for params in product(("primary", "held"), (2, 0, 15, 42), MASKS, TIMINGS):
        bank, loc, near, science, at_second = discharge(radius, *params)
        suffix, originals = query(bank, loc, near, science)
        key = "/".join(map(str, params))
        cases[key] = dict(
            science=science, query=suffix, atSecond=at_second, originals=originals
        )
        for u in science.keys() | suffix.keys():
            doors[u] = near[int(u)]
    return dict(doors=doors, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    records = acquire(12)
    assert records == acquire(13)
    raw = json.dumps(records, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(f"{len(records['cases'])} post-clearance inquiries matched on both collars.")
