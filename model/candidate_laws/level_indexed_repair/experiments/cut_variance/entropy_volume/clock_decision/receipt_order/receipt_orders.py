"""Measure 45 and 66 under every fixed order of 66's incoming contacts."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT))
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402

MASKS = (2, 3, 6, 7, 10, 11, 14, 15)
FUNDS = [26] * 11 + [144] * 10


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inventory(words, order):
    return Counter(
        (("receipt", order[(w & 7) - 3]) if w & 7 >= 3 else ("issue", w & 7), w >> 3)
        for w in words
    )


def bounded_batches(clear):
    run = reserve(clear, FUNDS)
    advance_reserved(run, FUNDS, limit=0)
    start = int(run.credit[66] + run.debit[66])
    groups = []
    while not run.settled:
        advance_reserved(run, limit=1)
        end = int(run.credit[66] + run.debit[66])
        if end != start:
            ops = [w & 7 for w in run.words(66)[start:end].tolist()]
            if ops[0] >= 3:
                assert all(w >= 3 for w in ops)
                groups.append([int(run.priority[66, w - 3]) for w in ops])
            start = end
    return run, groups


def measure(seed):
    archive = CUT if seed == 1500 else CUT / "nested_sources"
    original = unpack(archive / f"books-202-{seed}.json.gz")
    paired = unpack(HERE.parents[1] / "material_probe" / f"paired-{seed}.json.gz")
    opening = prepare(202, seed=seed, stock=4, reverse_priority=True)
    registered = tuple(map(int, opening.priority[66]))
    assert set(registered) == {45, 43, 95}
    rows = {}
    for order in permutations(registered):
        rows[",".join(map(str, order))] = arms = {}
        priority = opening.priority.copy()
        priority[66] = order
        root = Settlement(replace(opening, priority=priority)).advance()
        for m in MASKS:
            clear = settle(root, grants(m, original["sourcePairs"], "location"))
            if order == registered:
                assert (
                    paid_words(root, clear)
                    == original["modes"]["location"]["runs"][str(m)]["words"]
                )
                run, groups = bounded_batches(clear)
            else:
                run = settle(clear, FUNDS)
            words = paid_words(clear, run)
            standard = paired[str(m)]["11+10"]
            assert words.keys() == standard.keys()
            assert all(w == standard[h] for h, w in words.items() if h != "66")
            assert inventory(bytes.fromhex(words["66"]), order) == inventory(
                bytes.fromhex(standard["66"]), registered
            )
            out = arms[m] = {"receiverWords": words["66"]}
            if order == registered:
                assert words == standard
                out.update(
                    groups=groups,
                    senderWords=words["45"],
                    openingCredits=[int(clear.credit[45]), int(clear.credit[66])],
                    firstOrdinal=int(clear.sent[45, 0]) + 1,
                )
    # Reversing an unrelated station's priority must leave both enrolled books intact.
    priority = opening.priority.copy()
    priority[26] = priority[26][::-1].copy()
    assert list(priority[26]) != list(opening.priority[26])
    root = Settlement(replace(opening, priority=priority)).advance()
    for m in MASKS:
        clear = settle(root, grants(m, original["sourcePairs"], "location"))
        words = paid_words(clear, settle(clear, FUNDS))
        assert all(words[h] == paired[str(m)]["11+10"][h] for h in ("45", "66"))
    print(
        f"Passed native acquisition and remote-priority control for {seed}", flush=True
    )
    return {
        "registeredOrder": registered,
        "senderPriority": opening.priority[45].tolist(),
        "orders": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    data = json.dumps(
        {s: measure(s) for s in (1500, 1501)}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "receipts.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == data
