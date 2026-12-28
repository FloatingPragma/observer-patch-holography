"""Prepare two retained source units and read an unlabeled two-prong payment."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "target_sign" / "acquire.py"))
lab, sphere, price = (LAB[name] for name in ("lab", "sphere", "price"))
U, F = LAB["U"], LAB["F"]
DOORS = sphere.chart(U)
PARK = LAB["PARK"][0]


def funded(bank, ids, grants):
    homes = [ids[z] for z in grants]
    cp = sphere.reserve(bank, homes)
    sphere.advance_reserved(cp, homes, limit=0)
    return cp


def issues(bank, ids, payers):
    before = lab["counts"](bank)
    if payers:
        assert lab["mounted"](bank, [ids[u] for u in payers]) == 0
    return lab["delta"](bank, before)


def panel(width, priority, reporters):
    bare, ids, _ = lab["apparatus"](width, priority, False, reporters)
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    for v in DOORS:
        stock[ids[v]] = 1
        hand[ids[v]] = sphere.chart(v).index(U)
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    rows = {}
    for held in (1, 2):
        for j in range(3):
            captures = held + j
            grants = [F] * (3 * captures) + [PARK] * (12 - 3 * captures)
            bank = funded(cold, ids, grants)
            source = issues(bank, ids, [F] * (3 * captures))
            prep = issues(bank, ids, [U] * j)
            shots = []
            for v in (*DOORS, None):
                cp = funded(bank, ids, [PARK if v is None else v])
                incident = issues(cp, ids, [] if v is None else [v])
                before = lab["counts"](cp)
                paid = 0
                while (result := int(lab["mounted"](cp, [ids[U]]))) == 0:
                    paid += 1
                    assert paid <= 2
                assert result == 8
                shots.append(
                    dict(
                        payer=v,
                        incident=incident,
                        out=lab["delta"](cp, before),
                        refusal=result,
                    )
                )
            rows[f"{held}/{j}"] = dict(
                grants=grants,
                source=source,
                prep=prep,
                assay=lab["inventory"](bank, ids, reporters),
                work=price(bank, ids, [U])[str(U)],
                shots=shots,
            )
    return rows


def acquire(width):
    with gzip.open(HERE.parent / "recurring_charge/books.json.gz") as stream:
        reporters = json.load(stream)["reporters"]
    return [panel(width, priority, reporters) for priority in (0, 1)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = acquire(5)
    assert result == acquire(9)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Two prongs and controls agree on both Level 202 collars.")
