"""Let 47 fund a witnessed task from its three local credit intervals alone."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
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
from source_records import load, source_archive  # noqa: E402


PAIRS = ((0, 3), (2, 9), (4, 13), (6, 1))


def issue(bank, home, number):
    pay(bank, array("i", [home]) * number)


def mount(parent, mode):
    bank = reserve(parent, {47: 9, 13: 3})
    start = checkpoint(bank)
    advance_reserved(bank, {47: 9, 13: 3}, limit=0)
    markers = sorted(
        (v, amount)
        for (h, v), amounts in bank.funding_log.items()
        if h == 47
        for amount in amounts
    )
    assert [amount for _, amount in markers] == [1] * 43 + [9]
    assert len(set(v for v, _ in markers)) == 44
    counts = []
    for n in (7, 14, 43):
        lo, hi = markers[n - 1][0], markers[n][0]
        counts.append(int(((bank.words(47)[lo:hi] & 7) >= 3).sum()))
    a, b, c = counts
    x = 2 - a // 3 - int(c % 3 == 0)
    y = 2 - int(b == 0) - int(c >= 3)
    early = (x - y) % 2 == 0
    if mode == "reverse":
        early = not early
    if mode == "blind":
        early = True
    assert bank.stock[26] == 1
    if early:
        issue(bank, 47, 9)
    can_spend = bank.stock[26] >= 4
    if can_spend:
        issue(bank, 26, 3)
    issue(bank, 13, 3)
    if not early:
        issue(bank, 47, 9)
    if not can_spend:
        issue(bank, 26, 3)
    assert not bank.remaining and bank.stock[26] == 2
    return dict(fundingAt47=markers, task=since(bank, start)), bank


def acquire():
    historic = source_archive(1503)
    installed = load(HERE / "held-books.json.gz")
    cold = Settlement(prepare(202, seed=1503, stock=4, reverse_priority=True)).advance()
    result = {}
    for m in range(16):
        order = grants(m, PAIRS, "location")
        simultaneous = settle(cold, order)
        serial = reserve(cold, order)
        for h in reversed(order):
            advance_reserved(serial, [h])
        original = historic["modes"]["location"]["runs"][str(m)]["words"]
        assert since(simultaneous, checkpoint(cold)) == original
        assert (simultaneous.sent == serial.sent).all() and (
            simultaneous.stock == serial.stock
        ).all()
        row = dict(serial=since(serial, checkpoint(cold)))
        final = None
        for method, source, modes in (
            ("native", simultaneous, ("true", "reverse", "blind")),
            ("serial", serial, ("true",)),
        ):
            train = reserve(source, {47: 43})
            for i in range(43):
                before = checkpoint(train)
                advance_reserved(train, [47])
                assert since(train, before) == installed[f"1503/{m}"]["flights"][i]
            for mode in modes:
                row[f"{method}/{mode}"], bank = mount(train, mode)
                fields = ("stock", "hand", "credit", "debit", "sent")
                if final is None:
                    final = {f: getattr(bank, f).copy() for f in fields}
                assert all((getattr(bank, f) == v).all() for f, v in final.items())
        result[str(m)] = row
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "work-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "64 local-clock-controlled work trials and 16 reordered source preparations reproduced."
    )
