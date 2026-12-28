"""Follow one freely discharged unit at a time, and hold or resume selected echoes."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire_beams import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)

sys.path.insert(0, str(HERE))
from source_records import source_archive  # noqa: E402

CALLER = 47
PROBE = 70
DOSE = 64
PAIRS = ((0, 3), (2, 9), (4, 13), (6, 1))


def planned_reply(source, target):
    """Find the first complete excursion through the target, with all earlier visits retained."""
    near = source.near.tolist()
    hands = source.hand.tolist()
    for shot in range(1, DOSE + 1):
        path = [CALLER]
        entered = None
        while path[-1] != source.a.sink:
            h = path[-1]
            v = near[h][hands[h]]
            hands[h] = (hands[h] + 1) % 3
            path.append(v)
            if v == target and entered is None:
                entered = len(path) - 1
            if v == CALLER:
                if entered is not None:
                    return shot, path, entered
                entered = None
    raise ValueError("No eligible reply")


def intervention(source, target, mode):
    shot, path, entered = planned_reply(source, target)
    budget = {CALLER: shot}
    if mode == "extra":
        budget[PROBE] = 3
    bank = reserve(source, budget)
    for _ in range(shot - 1):
        advance_reserved(bank, [CALLER])
    start = checkpoint(bank)
    advance_reserved(bank, [CALLER], limit=0)
    pay(bank, array("i", path[:entered]))
    assert bank.stock[target] == 2 and (bank.stock[bank.a.active] == 2).sum() == 1
    contact = checkpoint(bank)
    if mode == "extra":
        assert int(CALLER in bank.near[PROBE]) == 1
        advance_reserved(bank, {PROBE: 3}, limit=0)
        pay(bank, array("i", [PROBE] * 3))
        assert bank.stock[target] == 2
    marked = checkpoint(bank)
    if mode != "held":
        pay(bank, array("i", path[entered:-1]))
    stop = checkpoint(bank)

    # Read each phase from the one retained native journal.
    def frame(before, after):
        import numpy as np

        return {
            str(h): bank.words(h)[before[h] : after[h]].tobytes().hex()
            for h in np.flatnonzero(before != after)
        }

    assert not bank.remaining
    return dict(
        shot=shot,
        toTarget=frame(start, contact),
        inserted=frame(contact, marked),
        onward=frame(marked, stop),
        finalStocks={h: int(bank.stock[h]) for h in (target, CALLER)},
    )


def acquire(seeds):
    out = {}
    for seed in seeds:
        native = source_archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for mask in range(16):
            source = settle(cold, grants(mask, PAIRS, "location"))
            assert (
                since(source, checkpoint(cold))
                == native["modes"]["location"]["runs"][str(mask)]["words"]
            )
            bank = reserve(source, {CALLER: DOSE})
            flights = []
            for _ in range(DOSE):
                start = checkpoint(bank)
                advance_reserved(bank, [CALLER])
                assert (bank.stock[bank.a.active] == 1).all()
                flights.append(since(bank, start))
            assert (
                not bank.remaining
                and bank.settled
                and int(bank.stock.sum() - source.stock.sum()) == DOSE
            )
            row = dict(flights=flights)
            if mask == 0 and seed in (1501, 1502):
                row["controls"] = {
                    f"{target}/{mode}": intervention(source, target, mode)
                    for target in (13, 51)
                    for mode in ("held", "resume", "extra")
                }
            out[f"{seed}/{mask}"] = row
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--held", action="store_true", help="Replay only the final 1503 holdout")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    named = [("held-books.json.gz", (1503,))]
    if not args.held:
        named.insert(0, ("books.json.gz", (1499, 1500, 1501, 1502)))
    for filename, seeds in named:
        data = json.dumps(acquire(seeds), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if args.record:
            path.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
    print("Registered free flights and selected hold/clock controls reproduced.")
