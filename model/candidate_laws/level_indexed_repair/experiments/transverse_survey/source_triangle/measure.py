"""Acquire bilateral triangle surveys on native, receipt-triggered paid continuations."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1] / "cut_variance"
sys.path[:0] = [str(CUT / "shared_echo"), str(CUT)]
from echo import Settlement, advance_reserved, events, np, prepare, reserve  # noqa: E402
from acquire import grants, paid_words, settle  # noqa: E402

PLACES = (2, 3, 6, 7, 10, 11, 14, 15)
PATHS = [(43, 66), (95, 66), (43, 64, 93, 126, 95), (95, 126, 93, 64, 43), (43, 66, 95)]
GO, OUT, BACK = 4, 8, 16
PROBE = [26] * 11 + [144] * 10


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def actions(words):
    return {h: bytes(w & 7 for w in bytes.fromhex(s)) for h, s in words.items()}


def start(opening, raw):
    bank = reserve(opening, PROBE + [66] * 3)
    leg = list(opening.near[45]).index(66)
    ordinal = int(opening.sent[45, leg]) + 8
    advance_reserved(bank, PROBE, limit=1)
    while True:
        if bank.sent[45, leg] >= ordinal:
            hits = [
                e
                for e in events(bank, opening, 66)
                if e[2:5] == ["receive", 45, [45, leg, ordinal]]
            ]
            if hits:
                break
        assert not bank.settled
        advance_reserved(bank, limit=1)
    assert len(hits) == 1
    for h, prefix in actions(paid_words(opening, bank)).items():
        assert prefix == raw[h][: len(prefix)]
    bank.mask[66] |= GO
    advance_reserved(bank, [66] * 3, limit=1)
    for caller in (43, 95):
        gates = [
            e
            for e in events(bank, opening, caller)
            if e[2:4] == ["receive", 66] and e[5] & GO
        ]
        assert len(gates) == 1
        assert all(
            e[2] == "receive"
            for e in events(bank, opening, caller)
            if e[0] > gates[0][0]
        )
    return bank


def expose(started, opening, path, dose):
    middle = len(path) - 1
    route = (*path, *path[-2::-1])
    end = len(route) - 1
    budgets = [dose if i == middle else 3 for i in range(end)]
    by_home = Counter()
    for h, amount in zip(route, budgets):
        by_home[h] += amount
    bank = reserve(started, by_home)
    assert not np.any(bank.mask & (OUT | BACK))
    bank.mask[route[0]] |= OUT
    pending = [route[0]] * budgets[0]
    armed = {0}
    local_homes = set(route)
    cursors = {h: int(bank.debit[h] + bank.credit[h]) for h in local_homes}
    while True:
        advance_reserved(bank, pending, limit=1)
        pending = []
        for h in local_homes:
            end_index = int(bank.debit[h] + bank.credit[h])
            if end_index == cursors[h]:
                continue
            fresh = bank.words(h)[cursors[h] : end_index]
            cursors[h] = end_index
            for i in range(1, end + 1):
                if i in armed or route[i] != h:
                    continue
                slot = 3 + list(bank.priority[h]).index(route[i - 1])
                mark = OUT if i <= middle else BACK
                if any(int(w) & 7 == slot and (int(w) >> 3) & mark for w in fresh):
                    armed.add(i)
                    if i == middle:
                        bank.mask[h] |= BACK
                    if i < end:
                        pending.extend([h] * budgets[i])
        if len(armed) == len(route) or (bank.settled and not pending):
            break
    advance_reserved(bank, pending)
    assert bank.settled
    for h, total in by_home.items():
        assert total - bank.remaining[h] == sum(
            budgets[i] for i in range(end) if route[i] == h and i in armed
        )
    selected = local_homes | {45, 66}
    words = {
        str(h): bank.words(h)[int(opening.credit[h] + opening.debit[h]) :]
        .tobytes()
        .hex()
        for h in selected
    }
    return dict(armed=sorted(armed), words=words)


def acquire():
    ret = {}
    for seed in (1500, 1501):
        original = load(
            (CUT if seed == 1500 else CUT / "nested_sources")
            / f"books-202-{seed}.json.gz"
        )
        paired = load(CUT / f"entropy_volume/material_probe/paired-{seed}.json.gz")
        setup = prepare(202, seed=seed, stock=4, reverse_priority=True)
        root = Settlement(replace(setup, mask=setup.mask & np.uint8(3))).advance()
        out = ret[str(seed)] = {}
        for m in PLACES:
            opening = settle(root, grants(m, original["sourcePairs"], "location"))
            assert actions(paid_words(root, opening)) == actions(
                original["modes"]["location"]["runs"][str(m)]["words"]
            )
            started = start(opening, actions(paired[str(m)]["11+10"]))
            rows = out[str(m)] = {}
            for path in PATHS:
                rows["-".join(map(str, path))] = {
                    str(d): expose(started, opening, path, d) for d in (0, 3)
                }
            print("Acquired", seed, m, flush=True)
    return ret


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Acquisition requires assertions")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "surveys.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(target.read_bytes()) == data
