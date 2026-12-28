"""Measure charging work at actual receiving stores on the retained Level 202 relay."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE.parent / "acquire.py"))
lab, price, sphere, U, S, T, P, N = (
    base[k] for k in ("lab", "price", "sphere", "U", "S", "T", "P", "N")
)
R, Q, Z = 32676893, 32676977, 32670723
PROGRAMS = (
    "",
    "A",
    "B",
    "AA",
    "BB",
    "AB",
    "BA",
    "AAB",
    "ABA",
    "BAA",
    "AAAA",
    "AAA",
    "BBB",
    "BBBB",
)


def post(bank, ids, grants):
    sites = [ids[z] for z in grants]
    bank = sphere.reserve(bank, sites)
    sphere.advance_reserved(bank, sites, limit=0)
    return bank


def fire(bank, ids, payer, count):
    before = lab["counts"](bank)
    assert lab["mounted"](bank, [ids[payer]] * count) == 0
    return lab["delta"](bank, before)


def relay(bare, ids, reporters, prefix, mode, x):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    mask = np.zeros_like(bare.a.mask)
    for z, bit in ((S, 1), (T, 1), (P, 2)):
        stock[ids[z]] = 1
        hand[ids[z]] = sphere.chart(z).index(U)
        mask[ids[z]] = bit
    hand[ids[U]] = (sphere.chart(U).index(S) + (1 - x if mode == "local" else 0)) % 3
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=mask)
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    bank = post(cold, ids, prefix["grants"])
    for z, status, words in prefix["relay"]:
        before = lab["counts"](bank)
        assert int(lab["mounted"](bank, [ids[z]])) == status
        assert lab["delta"](bank, before) == words
    assert lab["inventory"](bank, ids, reporters) == prefix["cut"]["doors"]
    assert price(bank, ids, [S, T, U, P, N]) == prefix["cut"]["work"]
    return bank


def take(bank, ids, reporters, program, pilot):
    grants = [P] * 11 + [R, Q] + [Z] * (3 * (4 - len(program)))
    for slot in program:
        grants += [P, Z, Z] if slot == "A" else [R] * 3
    grants.append(Q if pilot == "clock" else Z)
    cp = post(bank, ids, grants)
    opening = lab["inventory"](cp, ids, reporters)
    drives = []
    for slot in program:
        if slot == "B":
            drives.append([R, fire(cp, ids, R, 3)])
        drives.append([P, fire(cp, ids, P, 3)])
    if pilot == "material":
        drives.append([P, fire(cp, ids, P, 3)])
    if pilot == "clock":
        drives.append([Q, fire(cp, ids, Q, 1)])
    before = lab["inventory"](cp, ids, reporters)
    inlet = price(cp, ids, [S, T, P, U])
    start = lab["counts"](cp)
    while (status := int(lab["mounted"](cp, [ids[U]]))) == 0:
        pass
    assert status == 8
    science = lab["delta"](cp, start)
    outlet = price(cp, ids, [S, T, P, U])
    return dict(
        grants=grants,
        opening=opening,
        drives=drives,
        before=before,
        inlet=inlet,
        payout=science,
        outlet=outlet,
        stop=status,
    )


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def run(width):
    reference = read(HERE.parent / "books.json.gz")
    old = read(HERE.parents[2] / "recurring_charge/books.json.gz")
    data = {}
    for pr in (0, 1):
        bare, ids, _ = lab["apparatus"](width, pr, False, old["reporters"])
        for a in (P, R, Q, U, S, T, Z):
            assert all(
                bare.near[ids[a], i] == ids[v] for i, v in enumerate(sphere.chart(a))
            )
        for mode in ("live", "local"):
            for x in (-1, 0, 1):
                key = f"{pr}/{mode}/{x}"
                bank = relay(bare, ids, old["reporters"], reference[key], mode, x)
                for pilot in (
                    ("park", "clock", "material") if mode == "live" else ("park",)
                ):
                    for program in (
                        PROGRAMS
                        if mode == "live"
                        else ("", "A", "B", "AB", "BA", "AAB")
                    ):
                        data[f"{key}/{pilot}/{program or 'off'}"] = take(
                            bank, ids, old["reporters"], program, pilot
                        )
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"{len(data)} programs reproduced on both physical collars.")
