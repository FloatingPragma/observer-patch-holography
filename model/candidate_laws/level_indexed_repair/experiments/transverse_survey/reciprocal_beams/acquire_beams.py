"""Pass 144 terminally captured units through five working homes, one at a time."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1] / "cut_variance"
AMP = CUT / "source_telemetry/held_work/source_amplitude"
sys.path.insert(0, str(CUT / "source_telemetry/held_work"))
from measure import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    since,
)
from acquire import settle  # noqa: E402

INSIDE = (30, 15, 4, 1, 2)
GATES = (6, 9, 11, 13, 28, 47, 51)
PERIOD = 144


def archive(seed):
    base = (
        CUT / "nested_sources/books-202-1501.json.gz"
        if seed == 1501
        else AMP / "parity_report/recovery/held/books.json.gz"
    )
    return json.loads(gzip.decompress(base.read_bytes()))


def shoot(base, caller, shutter):
    region = set(INSIDE)
    assert all(int(base.stock[h]) == 1 for h in region)
    bank = reserve(base, {caller: 3 * PERIOD})
    start = checkpoint(bank)
    advance_reserved(bank, {caller: 3 * PERIOD}, limit=0)
    near = {h: tuple(map(int, bank.near[h])) for h in region | {caller}}
    assert sum(v in region for v in near[caller]) == 1
    hands = {h: int(bank.hand[h]) for h in near}
    actions = array("i")

    def issue(h):
        actions.append(h)
        v = near[h][hands[h]]
        hands[h] = (hands[h] + 1) % 3
        return v

    for _ in range(PERIOD):
        for _ in range(3):
            v = issue(caller)
            while v in region and not (shutter and v == 4):
                v = issue(v)
    pay(bank, actions)
    assert all(hands[h] == int(bank.hand[h]) for h in hands)
    assert all(bank.stock[h] == 1 for h in region if not shutter or h != 4)
    assert int(bank.stock.sum() - base.stock.sum()) == 3 * PERIOD
    return since(bank, start)


def run():
    rows = {}
    for seed in (1501, 1502):
        stored = archive(seed)
        base = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        pairs = [(0, 3), (2, 9), (4, 13), (6, 1)]
        for m in range(16):
            source = settle(base, grants(m, pairs, "location"))
            assert (
                since(source, checkpoint(base))
                == stored["modes"]["location"]["runs"][str(m)]["words"]
            )
            rows[f"{seed}/{m}"] = {f"open/{h}": shoot(source, h, False) for h in GATES}
            if m == 0:
                rows[f"{seed}/{m}"].update(
                    {f"shut/{h}": shoot(source, h, True) for h in (9, 47)}
                )
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if options.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("224 native beams and four shutter controls reproduced.")
