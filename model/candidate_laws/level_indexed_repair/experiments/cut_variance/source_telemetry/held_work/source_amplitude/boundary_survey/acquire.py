"""Use ordinary native payments to illuminate every inward door once."""

import argparse
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, CUT, load

sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import (
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    Settlement,
    since,
)
from acquire import settle


def continue_survey(parent, region):
    near = parent.near.tolist()
    exterior = sorted({v for h in region for v in near[h] if v not in region})
    assert parent.a.sink not in exterior
    funding = {h: 3 for h in exterior}
    bank = reserve(parent, funding)
    advance_reserved(bank, funding, limit=0)
    hand = bank.hand.tolist()
    actions = array("i")
    for origin in exterior:
        for _ in range(3):
            h = origin
            while True:
                actions.append(h)
                v = near[h][hand[h]]
                hand[h] = (hand[h] + 1) % 3
                if v not in region:
                    break
                h = v
    pay(bank, actions)
    assert bank.hand.tolist() == hand
    assert all(bank.stock[h] == parent.stock[h] for h in region)
    assert bank.stock.sum() == parent.stock.sum() + sum(funding.values())
    return bank, since(bank, checkpoint(parent))


def survey(parent, region):
    assert all(parent.stock[h] == 1 for h in region)
    return continue_survey(parent, region)[1]


def run():
    result = {}
    for seed in (1499, 1500, 1501):
        archive = (
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        source = load(archive)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        assert (cold.stock[cold.a.active] == 1).all()
        regions = {
            "A": A,
            "B": B,
            "union": A | B,
            "tree": A | B | {5, 12},
            "loop": A | B | {41, 64},
        }
        for mask in range(16):
            base = settle(cold, grants(mask, source["sourcePairs"], "location"))
            assert (
                since(base, checkpoint(cold))
                == source["modes"]["location"]["runs"][str(mask)]["words"]
            )
            result[f"{seed}/{mask}"] = {
                name: survey(base, region) for name, region in regions.items()
            }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Five native surveys on each of 48 prior clearings reproduced.")
