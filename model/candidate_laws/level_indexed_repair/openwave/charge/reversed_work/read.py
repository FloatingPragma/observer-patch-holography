"""Recover directional prices and full work from independently read bilateral books."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parents[2]
    / "experiments/particle_identification/photon/charged_target/converted_pair/rest_probe"
)
OLD = run_path(str(SOURCE / "read.py"))
load, observe = OLD["load"], OLD["observe"]
R, X, L, P, FINAL_RECEIVER = 32676866, 32676889, 32676876, 32676871, 32670725


def verify(rows):
    earlier = load(SOURCE / "books.json.gz")
    totals = {}
    for sense, outlet in product((-1, 1), (R, L)):
        trials = rows[f"{sense}/{outlet}"]
        endpoints = []
        for name in ("blank", "caught"):
            row = trials[name]
            occupied = name == "caught"
            case, door = "flight" if occupied else "blank", "R" if outlet == R else "L"
            calibration = earlier[f"{sense}/{case}/X/{door}/probe"]
            credits = Counter({X: int(occupied)})
            for label, u in (
                ("X", X),
                ("L", L),
                ("P", P),
                ("O", FINAL_RECEIVER),
                ("R", R),
            ):
                assert row["opening"][label] == [credits[u], 0]
            edges = [(R, X)]
            if occupied:
                edges.append((X, outlet))
            probe = [observe(a, b, credits) for a, b in edges]
            job = observe(R, P, credits)
            assert row["probeAndJob"] == probe + [job]
            assert row["bids"] == calibration["bids"]
            price = row["bids"].index(job)
            assert row["price"] == price
            edges.append((R, P))
            grants = [R] * (1 + price) + row["topups"]
            assert len(row["topups"]) == len(row["completionBooks"])
            for start, book in zip(row["topups"], row["completionBooks"], strict=True):
                edges.extend(OLD["remainder_path"](start, book))
            words = defaultdict(bytearray)
            for payer, recipient in edges:
                words[str(payer)].append(OLD["peers"](payer).index(recipient))
                words[str(recipient)].append(3 + OLD["inbound"](recipient).index(payer))
            assert {u: v.hex() for u, v in words.items()} == row["allDelta"]
            inventory, doors, _ = OLD["checked_endpoint"](
                [X] if occupied else [], grants, edges
            )
            expected = {P: 1, FINAL_RECEIVER: 1, X: 1}
            if outlet == L:
                expected[L] = 1
            assert inventory == expected and doors == {X: 1}
            endpoints.append((inventory, doors))
            assert (
                len(grants) == row["total"] == sum(inventory.values()) - int(occupied)
            )
            totals[sense, outlet, name] = (price, len(grants))
        assert endpoints[0] == endpoints[1]
        a, b = (trials[name]["allDelta"] for name in ("blank", "caught"))
        changed = {u for u in (a.keys() | b.keys()) if a.get(u) != b.get(u)}
        assert changed == ({str(R)} if outlet == R else set())
    assert len(rows) == 4
    for sense in (-1, 1):
        for k, expected in enumerate((Fraction(1, 2), Fraction(0))):
            gap = {
                v: totals[sense, v, "blank"][k] - totals[sense, v, "caught"][k]
                for v in (R, L)
            }
            assert Fraction(gap[R] - gap[L], 2) == expected
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    readings = json.loads(gzip.decompress((HERE / "readings.json.gz").read_bytes()))
    result = verify(readings)
    for outlet in (R, L):
        print(
            "X pays",
            outlet,
            "blank/caught (local, fully restored):",
            result[1, outlet, "blank"],
            result[1, outlet, "caught"],
        )
    print("Half-difference of savings: local 1/2 grant; fully restored 0.")
