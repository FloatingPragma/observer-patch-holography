"""Read the complete intake and payout cuts between primary clock ticks."""

from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRICES = run_path(str(HERE / "read.py"))


def interval(book, home, offset, sparse, checked):
    stock = 2 + sum(int(t[1]) == sparse for t in book["early"]) - sum(int(t[0]) == sparse for t in book["early"])
    raw = bytes.fromhex(book["books"][str(sparse)])
    sides = PRICES["OLD"]["READ"]["decode"](home, offset, False, bytes(x % 8 for x in raw).hex())
    events, position = [], 0
    for incoming, block in groupby(sides, key=lambda side: side >= 3):
        codes = list(block)
        position += len(codes)
        label = "issue"
        if incoming:
            source = [u for u in (3, 5) if u in codes]
            assert len(source) == 1 and codes.count(source[0]) == 1
            label = "primary" if source == [3] else "intervening"
            stock += len(codes)
        else:
            stock -= len(codes)
            assert stock == 1
        if not events and label != "primary":
            continue
        price = 13-stock
        assert 0 < price <= 12 and position < len(raw)
        assert (raw[position] % 8 < 3) == incoming  # Next opposite action closes the block.
        events.append((label, 21 - 2*price))
        if label == "primary":
            k = sum(name == "primary" for name, _ in events)-1
            cut, bought, _ = checked[k]
            assert position == cut and price == bought[0].count(8)
            if k == 2:
                break
    assert [label for label, _ in events] == ["primary","issue","intervening","issue"]*2 + ["primary"]
    values = [x for _, x in events]
    for start in (0, 4):
        a, low, b, low2, c = values[start:start+5]
        assert a == b == -c and abs(a) == 1 and low == low2 == -3
        assert low < min(a,b) and low2 < min(b,c)
    first = 0 if values[0] == 1 else 4
    signs = values[first:first+5]
    assert sum(a*b < 0 for a,b in zip(signs, signs[1:])) == 3
    return values


def main():
    spatial = PRICES["load"](HERE.parent / "books.json.gz")
    local = PRICES["load"](HERE / "books.json.gz")
    disc, _, offset, orbits, _, _ = PRICES["S"]["layout"](202,0)
    for rev in (0, 1):
        for key in ("0/0/0", "4/0/4"):
            data = spatial[f"202/0/0/{rev}"][key]
            held = local[str(rev)][key]
            for orbit in orbits:
                h = orbit[0]
                u = disc.sparse(h)
                answers = interval(data, h, offset[h], u, held["cuts"][str(u)])
                if not rev:
                    print(u, key, answers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
