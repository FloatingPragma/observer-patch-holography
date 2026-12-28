"""Measure all three upfront doses through clearance on the ambiguous ninth gates."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT))
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402

sys.path.insert(0, str(HERE))
from read import DOORS, SEEDS, archive, decode_arm  # noqa: E402


def trial(gate, dose):
    bank = reserve(gate, [66] * dose)
    advance_reserved(bank, [66] * dose)
    assert bank.settled and not bank.remaining
    contacts = {}
    for target in (66, *DOORS):
        words = bank.words(target)[len(gate.words(target)) :].tobytes()
        contacts[str(target)] = words.hex()
    return contacts


def acquire(seed):
    original, paired, tasks = archive(seed)
    root = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    result = {}
    for k, task in sorted(tasks.items(), key=lambda kv: int(kv[0])):
        ordinary = decode_arm(original, paired[k], task, k)
        rank = 9
        if not any(value[0] != value[1] for value in ordinary[str(rank)]["bounds"]):
            continue
        clear = settle(root, grants(int(k), original["sourcePairs"], "location"))
        assert (
            paid_words(root, clear) == original["modes"]["location"]["runs"][k]["words"]
        )
        funds = [26] * 11 + [144] * 10
        run = reserve(clear, funds)
        advance_reserved(run, funds, limit=0)
        slot = run.priority[66].tolist().index(45) + 3
        count = 0
        while not run.settled:
            previous = len(run.words(66))
            advance_reserved(run, limit=1)
            suffix = run.words(66)[previous:].tolist()
            if slot not in [w & 7 for w in suffix]:
                continue
            count += 1
            if count != rank:
                continue
            assert [w & 7 for w in suffix] == [slot]
            assert int(run.credit[66]) == task[str(rank)]["receipt"]
            opening = {}
            for h in (66, *DOORS):
                opening[str(h)] = dict(
                    credit=int(run.credit[h]),
                    debit=int(run.debit[h]),
                    sent=run.sent[h].tolist(),
                    near=run.near[h].tolist(),
                    priority=run.priority[h].tolist(),
                )
            result[k] = dict(
                opening=opening, words={str(d): trial(run, d) for d in (0, 1, 2)}
            )
        assert k in result and paid_words(clear, run) == paired[k]["11+10"]
    print(f"{seed}: {3 * len(result)} full continuations verified", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification uses assertions")
    raw = json.dumps(
        {str(seed): acquire(seed) for seed in SEEDS},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "funded.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
