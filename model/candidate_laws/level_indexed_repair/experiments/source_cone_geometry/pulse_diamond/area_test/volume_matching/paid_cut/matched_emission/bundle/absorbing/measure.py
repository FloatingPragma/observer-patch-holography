"""Acquire conserved, unmarked units using the reference law's mounted payments."""

from array import array
import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
DIAMOND = HERE.parents[5]
sys.path.insert(0, str(DIAMOND))
from read import CUT, MATERIAL, book, load

sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import Settlement, advance_reserved, checkpoint, grants, pay, prepare, reserve, since
from acquire import settle

GATES = (312, 444, 724)
EMITTER = 434
DOSES = (1, 4, 16, 64, 128, 377, 378)


def plain(raw):
    return {h: bytes(w & 7 for w in row).hex() for h, row in book(raw).items()}


def deposit(bank, count, gates, emitter=EMITTER):
    hand = bank.hand.tolist()
    near = bank.near.tolist()
    for _ in range(count):
        advance_reserved(bank, [emitter], limit=0)
        actions = array("i")
        home = emitter
        while home not in gates and home != bank.a.sink:
            actions.append(home)
            side = hand[home]
            hand[home] = (side + 1) % 3
            home = near[home][side]
        pay(bank, actions)
    assert bank.hand.tolist() == hand


def run():
    source = load(CUT / "nested_sources/books-202-1501.json.gz")
    light = load(MATERIAL / "paired-1501.json.gz")
    opening = prepare(202, seed=1501, stock=4, reverse_priority=True)
    cold = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
    out = {}
    for mode in (10, 11):
        clear = settle(cold, grants(mode, source["sourcePairs"], "location"))
        assert plain(source["modes"]["location"]["runs"][str(mode)]["words"]) == {
            int(h): w for h, w in since(clear, checkpoint(cold)).items()}
        ready = settle(clear, [26] * 11 + [144] * 10)
        assert plain(light[str(mode)]["11+10"]) == {
            int(h): w for h, w in since(ready, checkpoint(clear)).items()}
        assert np.all(ready.stock[ready.a.active] == 1)
        auxiliary = 3 if mode == 10 else 0
        bank = reserve(ready, {EMITTER: DOSES[-1], auxiliary: 1})
        stages = {}
        previous = 0
        for dose in DOSES:
            funds = dose - previous
            start = checkpoint(bank)
            deposit(bank, funds, GATES)
            stages[str(dose)] = since(bank, start)
            previous = dose
        controls = {}
        start = checkpoint(bank)
        deposit(bank, 1, GATES, auxiliary)
        controls["ancillary"] = since(bank, start)
        direct = reserve(ready, GATES)
        advance_reserved(direct, GATES, limit=0)
        pay(direct, array("i", GATES))
        controls["directSpend"] = since(direct, checkpoint(ready))
        bypass = reserve(ready, [EMITTER])
        deposit(bypass, 1, ())
        controls["unmounted"] = since(bypass, checkpoint(ready))
        assert np.all(bypass.stock[bypass.a.active] == 1)
        out[str(mode)] = dict(stages=stages, controls=controls)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    destination = HERE / "books.json.gz"
    if args.record:
        destination.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(destination.read_bytes()) == data
    print("Both native preparations, seven doses and three controls verified.")
