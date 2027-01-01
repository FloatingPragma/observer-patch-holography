"""Price the next informative receipt after the first exposure has cleared."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from layout import CASES, CHART, DATA, SITES, proposals  # noqa: E402


def setups():
    _, hands, _ = next(proposals(CASES["A/0"]))
    assert 27 not in hands
    for target in (16, 36):
        yield str(target), {**hands, 27: CHART[27].index(target)}


def acquire(priority, reverse):
    from acquire import Settlement, advance_reserved, books, prepare, reserve

    panel = {}
    a = prepare(
        0, placement=1, seed=1879, stock=1, reverse_priority=priority == "reversed"
    )
    for target, hands in setups():
        hand = a.hand.copy()
        for u in SITES:
            hand[u] = hands.get(
                u, next(k for k, v in enumerate(CHART[u]) if v is not None)
            )
        stock = a.stock.copy()
        stock[[7, 19]] = 0
        stock[[3, 5]] += 1
        panel[target] = []
        for bit in (0, 1):
            mark = a.mask * 0
            mark[3] = bit
            release = Settlement(replace(a, stock=stock, mask=mark, hand=hand))
            start = release.debit + release.credit
            release.advance(reverse=reverse)
            pages = {"start": books(release, start)}
            for u in SITES:
                bank = reserve(release, [u])
                advance_reserved(bank, [u], reverse=reverse)
                pages[str(u)] = books(bank, release.credit + release.debit)
                if u == 16:
                    second = reserve(bank, [u])
                    advance_reserved(second, [u], reverse=reverse)
                    pages["again"] = books(second, bank.credit + bank.debit)
            panel[target].append(pages)
    return panel


def check():
    from read import clear, plain

    primary = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = json.loads(gzip.decompress((HERE / "repair.json.gz").read_bytes()))
    assert set(data) == set(DATA)
    for p, panel in data.items():
        priority = DATA[p]["priority"]
        for target, hands in setups():
            twins = panel[target]
            assert len(twins) == 2
            for bit, pages in enumerate(twins):
                assert pages["start"] == primary[p]["A/0/together"][bit]["release"][0]
                state = (
                    [int(u not in (7, 19)) for u in SITES],
                    [
                        hands.get(
                            u, next(i for i, v in enumerate(CHART[u]) if v is not None)
                        )
                        for u in SITES
                    ],
                    [int(u == 3) * bit for u in SITES],
                    0,
                )
                initial = clear(state, (3, 5), priority, pages["start"])
                assert initial[2][19] == 0
                assert bytes.fromhex(pages["start"]["19"]) == bytes(
                    [3 + priority[19].index(16)]
                )
                assert "27" not in pages["start"]
                successes = []
                for u in SITES:
                    bid = pages[str(u)]
                    assert plain(bid) == plain(twins[0][str(u)])
                    post = clear(initial, (u,), priority, bid)
                    receipts = [
                        w // 8 for w in bytes.fromhex(bid.get("19", "")) if w % 8 >= 3
                    ]
                    if 1 in receipts:
                        assert receipts[0] == 1
                        successes.append(u)
                    if u == 16:
                        if target == "16":
                            first = bytes.fromhex(bid["19"])[0]
                            assert first == 8 * bit + 3 + priority[19].index(16)
                        extra = pages["again"]
                        clear(post, (u,), priority, extra)
                        assert plain(extra) == plain(twins[0]["again"])
                        if target == "36":
                            assert not receipts
                            first = bytes.fromhex(extra["19"])[0]
                            assert first == 8 * bit + 3 + priority[19].index(16)
                assert successes == ([16] if bit and target == "16" else [])
    print("19 at credit two: one grant only at 16, or two at 16 with 27 facing 36.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    if args.native or args.record:
        result = {}
        for priority in ("ordinary", "reversed"):
            result[priority] = acquire(priority, False)
            assert result[priority] == acquire(priority, True)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        dest = HERE / "repair.json.gz"
        if args.record:
            with dest.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
    check()
