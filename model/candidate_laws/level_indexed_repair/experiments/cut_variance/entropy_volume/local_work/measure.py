"""Price the three directly witnessed next payments at the responding observer."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1]
sys.path.insert(0, str(CUT))
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402

MASKS = (2, 3, 6, 7, 10, 11, 14, 15)
FUNDS = [26] * 11 + [144] * 10


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def price_trial(gate, dose):
    bank = reserve(gate, [66] * dose)
    advance_reserved(bank, [66] * dose, limit=1)
    contacts = []
    payers_book = gate.words(66)
    credits = int(bank.credit[66])
    assert credits == int(gate.credit[66])
    for word in bank.words(66)[len(payers_book) :].tolist():
        side = word & 7
        assert side < 3
        target = int(bank.near[66, side])
        ordinal = int(gate.sent[66, side]) + 1
        assert bank.sent[66, side] == ordinal
        # The receiver can identify this ticket in its own ordered suffix.
        incoming_slot = bank.priority[target].tolist().index(66)
        hits = []
        start = int(gate.credit[target])
        for i, w in enumerate(
            bank.words(target)[len(gate.words(target)) :].tolist(), 1
        ):
            assert w & 7 >= 3
            if w & 7 == incoming_slot + 3:
                assert w >> 3 == word >> 3
                hits.append(start + i)
        (receipt,) = hits
        contacts.append(
            dict(
                to=target,
                ticket=[66, side, ordinal],
                issue=credits,
                receipt=receipt,
                label=word >> 3,
            )
        )
    return contacts


def acquire(seed):
    path = (
        CUT if seed == 1500 else CUT / "nested_sources"
    ) / f"books-202-{seed}.json.gz"
    original = unpack(path)
    archived = unpack(HERE.parent / "material_probe" / f"paired-{seed}.json.gz")
    root = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    arms = {}
    for m in MASKS:
        clear = settle(root, grants(m, original["sourcePairs"], "location"))
        assert (
            paid_words(root, clear)
            == original["modes"]["location"]["runs"][str(m)]["words"]
        )
        run = reserve(clear, FUNDS)
        advance_reserved(run, FUNDS, limit=0)
        slot = run.priority[66].tolist().index(45) + 3
        rank = 0
        samples = {}
        while not run.settled:
            previous = int(run.credit[66] + run.debit[66])
            advance_reserved(run, limit=1)
            new = run.words(66)[previous:].tolist()
            if any(w & 7 == slot for w in new):
                rank += 1
                if rank in (8, 9):
                    assert all(w & 7 >= 3 for w in new)
                    peers = [int(run.priority[66, (w & 7) - 3]) for w in new]
                    end = int(run.credit[66])
                    samples[rank] = dict(
                        receipt=end - len(peers) + 1 + peers.index(45),
                        batch=peers,
                        taskRuns=[price_trial(run, d) for d in range(4)],
                    )
        assert set(samples) == {8, 9}
        assert paid_words(clear, run) == archived[str(m)]["11+10"]
        arms[m] = samples
    print(
        f"Matched all source and probe words; 64 task trials on opening {seed}.",
        flush=True,
    )
    return arms


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    raw = json.dumps(
        {s: acquire(s) for s in (1500, 1501)}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "tasks.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
