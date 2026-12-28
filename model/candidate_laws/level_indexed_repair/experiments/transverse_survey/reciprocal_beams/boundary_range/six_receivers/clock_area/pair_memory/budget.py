"""Flag a changed source sign, with the two-draw budget lottery paid by the same bank."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_pair import (  # noqa: E402
    DONORS,
    PAIRS,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    prepare_first,
    report,
    reserve,
    segment,
    since,
    source_archive,
)

# Each list supplies only the stream of ordinary source placements.
# The next use (science or lottery) is selected by earlier paid reports.
STREAMS = {
    "beforeLottery": [0, 1],
    "oddReference": [1, 0],
    "lotteryStops": [0, 0, 0, 1],
    "lotteryContinues": [0, 0, 1, 0, 1],
    "rejectedThenContinues": [0, 0, 0, 3, 1, 0, 1],
    "fixedHorizon": [0, 0, 1, 0, 0],
}


def trial(cold, historic, masks):
    it = iter(masks)
    source = prepare_first(cold, historic, next(it))
    first_cut = {h: int(source.credit[h] + source.debit[h]) for h in DONORS}
    stages = []

    def query(role):
        nonlocal source
        if stages:
            before = checkpoint(source)
            source.advance()
            assert source.settled and (source.stock[source.a.active] == 1).all()
            stages[-1]["clear"] = since(source, before)
        cut = {h: int(source.credit[h] + source.debit[h]) for h in DONORS}
        marker, bridge = segment(source, {h: 2 for h in DONORS})
        following, incoming = segment(marker, grants(next(it), PAIRS, "location"))
        source, recorded, agreed = report(following, "truth", first_cut, cut)
        stages.append(
            dict(role=role, separator=bridge, source=incoming, comparison=recorded)
        )
        return agreed

    changed = not query("science2")
    if not changed:
        while True:
            left = query("coinFirst")
            right = query("coinSecond")
            if left != right:
                break
        # In the accepted pair, equal-to-reference followed by different stops.
        if right:
            changed = not query("science3")
    assert next(it, None) is None
    bank = reserve(source, {15: 3, 30: 1, 51: 3})
    before = checkpoint(bank)
    advance_reserved(bank, {15: 3, 30: 1, 51: 3}, limit=0)
    if changed:
        pay(bank, array("i", [15]) * 3)
    pay(bank, array("i", [51]) * 3)  # Positive closing mark at 30 in every arm.
    return dict(
        stages=stages,
        final=since(bank, before),
        localAt30=[int(before[30]), int(bank.debit[30] + bank.credit[30])],
    )


def run():
    historic = source_archive(1502)
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    return {
        name: dict(masks=masks, **trial(cold, historic, masks))
        for name, masks in STREAMS.items()
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "budget-books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Six bounded, adaptive source lotteries and final funding windows verified.")
