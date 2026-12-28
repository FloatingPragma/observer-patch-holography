"""Run five different holds at the registered doses on the held source clearing."""

from argparse import ArgumentParser
from array import array
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from forecast import forecasts  # noqa: E402

sys.path.insert(0, str(HERE.parents[1]))
from acquire_beams import (  # noqa: E402
    GATES,
    INSIDE,
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)


def expose(source, caller, hold, dose):
    working = set(INSIDE) - {hold}
    money = {caller: 3 * dose}
    bank = reserve(source, money)
    start = checkpoint(bank)
    advance_reserved(bank, money, limit=0)
    hands = {h: int(bank.hand[h]) for h in working | {caller}}
    near = {h: [int(v) for v in bank.near[h]] for h in hands}
    script = array("i")
    for _ in range(3 * dose):
        h = caller
        while True:
            script.append(h)
            v = near[h][hands[h]]
            hands[h] = (hands[h] + 1) % 3
            if v not in working:
                break
            h = v
    pay(bank, script)
    assert not bank.remaining
    assert sum(money.values()) == int(bank.stock.sum() - source.stock.sum())
    assert all(bank.stock[h] == source.stock[h] == 1 for h in working)
    assert all(hands[h] == int(bank.hand[h]) == int(source.hand[h]) for h in hands)
    assert int(bank.hand[hold]) == int(source.hand[hold])
    return since(bank, start)


def acquire():
    enrolled = forecasts()
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    source = settle(cold, grants(3, [(0, 3), (2, 9), (4, 13), (6, 1)], "location"))
    assert (
        since(source, checkpoint(cold))
        == archive(1502)["modes"]["location"]["runs"]["3"]["words"]
    )
    return {
        str(h): {str(i): expose(source, i, h, n) for i in GATES}
        for h, (n, _) in enrolled.items()
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("35 native shutter windows rebuilt with restored working hands and reserves.")
