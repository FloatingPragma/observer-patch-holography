"""Decode the two return streams from seven successive bill differences."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAUSE = run_path(str(HERE / "read.py"))
BASE = run_path(str(HERE.parent / "read.py"))
archive = PAUSE["archive"]


def template(k, x, size=8):
    return tuple(
        (int("10010100"[(x + j) % 8]), int("1110"[(x + k + j) % 4]))
        for j in range(size)
    )


def parity(pairs):
    return tuple(s ^ f for s, f in pairs)


def decoder():
    words = {(k, x): template(k, x) for k in range(4) for x in range(8)}
    assert len({w[:6] for w in words.values()}) == 28
    assert len({parity(w[:6]) for w in words.values()}) == 26
    a, b = words[0, 4], words[1, 7]
    assert a[:6] == b[:6] and (a[6], b[6]) == ((0, 1), (1, 1))
    sizes = []
    for mask in range(16):
        labels = {
            tuple((mask >> (2 * s + f)) & 1 for s, f in w[:7]) for w in words.values()
        }
        sizes.append(len(labels))
    assert [i for i, n in enumerate(sizes) if n == 32] == [6, 9]
    table = {parity(w[:7]): key for key, w in words.items()}
    assert len(table) == 32
    return table


def distance(start, last, increase):
    """start dates the first group, last the start of the final seven."""
    k, x = start
    phase, z = last
    assert phase == k
    r = (z + 7 - x) % 8
    costs = [2 - s - f for s, f in template(k, x)]
    assert sum(costs) == 7
    turns, gap = divmod(increase - sum(costs[:r]), 7)
    assert turns >= 0 and gap == 0
    return 8 * turns + r


def check():
    # These checks cover the native words and the six original sets of bids.
    PAUSE["check"]()
    BASE["check"]()
    table = decoder()
    books = archive(HERE.parent / "books.json.gz", BASE["DIGEST"])
    extra = archive(
        HERE.parent / "bids.json.gz",
        "429d905f04e611f4305e0616d9160593e4f910195426469a54cef80d55df1648",
    )
    pulses = archive(
        HERE / "pulses.json.gz",
        "40a4e5144b0b96d3aa02441ff7b2578cd39cbcdbbf2ef7945e021bacdcb7e794",
    )
    purchases = archive(
        HERE / "second_bids.json.gz",
        "2b54e911764326e0d0f47c3e70727f29c0933cef5f66a77c2347d67809593b1a",
    )
    seen = set()
    changes = {}
    windows = 0
    for lab, short, follow in zip(books, extra, pulses, strict=True):
        p, h, d, s, x, f, y = lab["sites"]
        offset = {662994: 0, 1728332: 7}[p]
        chart = {int(u): v for u, v in lab["chart"].items()}
        for u, v in follow["chart"].items():
            assert chart.setdefault(int(u), v) == v
        cs, cf, ch = (3 + chart[p][1].index(v) for v in (s, f, h))
        for k, arm in enumerate(("free", "F", "2", "Y")):
            if k == 2:
                run = follow["runs"][arm]
                bills = purchases[str(p)]
            else:
                run = lab["runs"][arm]
                bills = run["bills"] | short[arm]

            # Only the first eight bids are available to the predictor.
            def price(t):
                return bills[str(t)]["requests"][0].count("1")

            bits = tuple((price(t) - price(t - 1)) % 2 for t in range(25, 32))
            choice = table[bits]
            future = template(*choice, 64)
            held = price(31) + 2 - sum(future[7])
            assert choice == (k, offset) and price(32) == held
            changes[p, k] = held - price(31)

            # Compare the prediction to the addressed contacts on the unspent copy.
            groups = bytes.fromhex(run["words"][str(p)]).split(bytes(range(3)))[1:89]
            assert len(groups) == 88 and all(
                ch in g and len(g) == len(set(g)) for g in groups
            )
            actual = tuple((int(cs in g), int(cf in g)) for g in groups[24:])
            assert actual == future
            for j in range(58):
                label = table[parity(actual[j : j + 7])]
                seen.add(label)
                assert label == (k, (offset + j) % 8)
                assert template(*label, 64 - j) == actual[j:]
                windows += 1
            for t in range(25, 33):
                assert price(t) - price(t - 1) == 2 - sum(actual[t - 25])
            if k == 2:
                # Three issues in each group return P's hand to zero.
                for t in range(24, 33):
                    balance = 321 - 3 * t + sum(map(len, groups[:t]))
                    BASE["purchase"](
                        chart,
                        {v: balance if v == p else 0 for v in (p, *chart[p][0])},
                        {p: 0},
                        (p,),
                        bills[str(t)],
                    )
            else:
                for end in (87, 88):
                    j = end - 24
                    last = table[parity(actual[j - 7 : j])]
                    earlier = table[parity(actual[j - 15 : j - 8])]
                    assert earlier == last
                    amount = price(end) - price(24)
                    assert distance(choice, last, amount) == j
                    assert distance(choice, earlier, amount - 7) == j - 8
    assert set(table.values()) == seen and windows == 464
    return changes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
