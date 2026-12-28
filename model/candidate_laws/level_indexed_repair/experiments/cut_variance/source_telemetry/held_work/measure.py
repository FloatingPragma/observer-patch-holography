"""Fund four sources, hold two payers, and spend their retained receipts natively."""

import argparse
from array import array
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path.insert(0, str(CUT))
from acquire import Settlement, advance_reserved, grants, prepare, reserve  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402

GATES = (10, 11)
REPORTERS = (4, 6)
MASKS = (0, 4, 8, 12)


def checkpoint(bank):
    return bank.debit + bank.credit


def since(bank, start):
    end = checkpoint(bank)
    return {
        str(h): bank.words(h)[start[h]:].tobytes().hex()
        for h in np.flatnonzero(end != start)
    }


def pay(bank, actions):
    if actions:
        view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        status = native().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                  bank.front.shape[1], actions.buffer_info()[0], len(actions))
        if status:
            raise RuntimeError(f"native payment failed ({status})")
        del actions[:]


def hold(bank, donors, ask=False):
    """Service one admitted unit at a time, stopping at either held home or the sink."""
    hand, near = bank.hand.tolist(), bank.near.tolist()
    actions = array("i")
    pending = set(REPORTERS) if ask else set()
    for h in donors:
        while h != bank.a.sink and h not in GATES:
            side = hand[h]
            actions.append(h)
            hand[h] = (side + 1) % 3
            h = near[h][side]
            if h in pending:
                pay(bank, actions)
                local = bank.words(h)
                assert local[-1] >> 3 & 1 and local[-1] & 7 >= 3
                assert not np.any(local[:-1] >> 3 & 1)
                prior = local[:-1] & 7
                sent = int(np.count_nonzero(prior < 3))
                measured = sent - (len(prior) - sent) - 3
                assert measured in (0, 1)
                bank.mask[h] |= (2 if h == 4 else 8) << measured
                pending.remove(h)
    pay(bank, actions)
    assert bank.hand.tolist() == hand
    assert all(bank.stock[u] == 1 for u in np.flatnonzero(bank.a.active) if u not in GATES)


def tasks(bank):
    """Only each held payer is enabled. Its service ends at its resident reserve."""
    start = checkpoint(bank)
    for gate in GATES:
        pay(bank, array("i", [gate]) * int(bank.stock[gate] - 1))
    assert all(bank.stock[h] == 1 for h in GATES)
    return since(bank, start)


def run(seed):
    parent = CUT / "nested_sources" if seed == 1501 else CUT
    old = json.loads(gzip.decompress((parent / f"books-202-{seed}.json.gz").read_bytes()))
    opening = prepare(202, seed=seed, stock=4, reverse_priority=True)
    cold = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
    assert (cold.stock[cold.a.active] == 1).all()
    assert [cold.near[g, 0] for g in GATES] == [23, 22]
    assert all(other not in cold.near[g] for g, other in [(10, 11), (11, 10)])
    direct = {g: 3 for g in GATES}
    calibration = reserve(cold, direct)
    advance_reserved(calibration, direct, limit=0)
    out = dict(coldBooks={str(h): cold.words(h).tobytes().hex() for h in REPORTERS},
               calibration=tasks(calibration), source={}, arms={})
    for m in MASKS:
        donors = grants(m, old["sourcePairs"], "location")
        for mount in ("early", "late"):
            start = checkpoint(cold)
            source = reserve(cold, donors)
            advance_reserved(source, donors, limit=0 if mount == "early" else -1)
            if mount == "early":
                hold(source, donors)
            raw = since(source, start)
            if mount == "late":
                old_words = old["modes"]["location"]["runs"][str(m)]["words"]
                assert source.settled and raw == {
                    h: bytes(x & 7 for x in bytes.fromhex(w)).hex() for h, w in old_words.items()
                }
            out["source"][f"{m}/{mount}"] = raw
            modes = ["blank", "ask"]
            if seed == 1501 or (seed, mount) in ((1499, "late"), (1500, "early")):
                modes.append("mute")
            for query in modes:
                funding = [0] * (0 if query == "blank" else 32)
                bank = reserve(source, funding)
                if funding:
                    advance_reserved(bank, funding, limit=0)
                    if query == "ask":
                        bank.mask[0] |= 1
                    hold(bank, funding, ask=query == "ask")
                out["arms"][f"{m}/{mount}/{query}"] = dict(
                    query=since(bank, checkpoint(source)), tasks=tasks(bank))
        print(seed, m, flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    data = {seed: run(seed) for seed in (1499, 1500, 1501)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
