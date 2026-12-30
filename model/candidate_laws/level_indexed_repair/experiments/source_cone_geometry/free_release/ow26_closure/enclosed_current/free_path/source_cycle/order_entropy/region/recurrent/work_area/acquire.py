"""Buy 17 and 18 grants independently at each home and retain every raw local word."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[2] / "acquire.py"))
LAB = BASE["LAB"]


def purchase(bank, u, budget, sites):
    funding = {u: budget}
    buyer = LAB["reserve"](bank, funding)
    LAB["advance_reserved"](buyer, funding)
    assert buyer.settled and not buyer.remaining and not buyer.mask.any()
    assert buyer.funding_log == {(u, 0): (budget,)}
    assert not bank.credit.any() and not bank.debit.any()
    assert all(buyer.stock[v] == 1 for v in sites)
    return {
        "payer": u,
        "units": budget,
        "words": {str(v): buyer.words(v).tobytes().hex() for v in sites},
        "credit": [0] * len(sites),
        "debit": [0] * len(sites),
        "loss": int(buyer.stock[bank.a.sink] - bank.stock[bank.a.sink]),
    }


def measure(key, panel):
    seed, rev = map(int, key.split("/"))
    bare = BASE["make_opening"](seed, bool(rev), panel)
    sites = panel["sites"]
    readings = {}
    for setting in product(range(3), repeat=4):
        hand = bare.a.hand.copy()
        hand[sites] = setting
        bank = LAB["Settlement"](replace(bare.a, hand=hand)).advance()
        readings["".join(map(str, setting))] = {
            str(k): [purchase(bank, u, k, sites) for u in sites] for k in (17, 18)
        }
    return readings


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the missing archive.")
    panels = json.loads(
        gzip.decompress((HERE.parents[3] / "books.json.gz").read_bytes())
    )
    raw = json.dumps(
        {key: measure(key, panel) for key, panel in panels.items()},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified all 2,592 independent purchases.")
