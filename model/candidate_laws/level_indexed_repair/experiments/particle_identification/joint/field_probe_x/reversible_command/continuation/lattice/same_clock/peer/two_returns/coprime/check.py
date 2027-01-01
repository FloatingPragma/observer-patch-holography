"""Blind purchase reconstruction, held measurements and local payment audit."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PURCHASE = run_path(str(HERE.parent / "read.py"))["purchase"]
DIGEST = "053dd99cb33181de43088078dd7339a5345ca747a248cccfc88332cb1afbb320"


def period(a):
    return next(k for k in range(1, len(a) + 1) if a == a[k:] + a[:k])


def recover(prices):
    """Only the first 25 job prices. Neither the paths nor the later intake words."""
    deposits = [2 + prices[j - 1] - prices[j] for j in range(25, 49)]
    assert period(deposits) == 24

    def minimum(step):
        return [min(deposits[j::step]) for j in range(step)]

    slow, other = minimum(8), minimum(12)
    assert set(slow) == set(other) == {0, 1}
    assert all(slow[j % 8] + other[j % 12] == d for j, d in enumerate(deposits))
    assert period(slow) == 8 and period(other) == 3
    return slow, other[:3]


def audit(lab, row, offset):
    """Replay through settlement, carrying all five columns independently."""
    p, h, s, t, x = lab["sites"]
    pairs = {"XH": (x, h), "PS": (p, s), "PT": (p, t)}
    run = row["run"]
    chart = {int(k): v for k, v in run["chart"].items()}
    assert set(chart[p][0]) == {h, s, t}
    for u, near in ((t, [p, -1, -1]), (s, [p, x, -1]), (x, [s, -1, -1])):
        assert sorted(chart[u][0]) == sorted(near)
    books = defaultdict(bytearray)
    stock = Counter({p: 321, h: 321, s: 1, t: 1, x: 1})
    hand = Counter({t: offset})
    known = {u: Counter() for u in lab["sites"]}
    marks = defaultdict(list)
    lane = idle = group = 0
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(stock[u] - 1, 3)):
                paid = True
                slot = hand[u]
                hand[u] = (slot + 1) % 3
                books[u].append(slot)
                stock[u] -= 1
                v = chart[u][0][slot]
                if v < 0:
                    stock[-1] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            for i in sorted(slots):
                u = chart[v][1][i]
                stock[v] += 1
                books[v].append(i + 3)
                for source, k in known.items():
                    k[v] = k[v] + 1 if v == source else max(k[v], k[u])
                    if v in known and v != source:
                        marks[v, source].append(k[v])
        if lane:
            group += 1
            if str(group) in row["bills"]:
                PURCHASE(chart, stock, hand, (p,), row["bills"][str(group)])
        lane = 1 - lane
        idle = 0 if paid else idle + 1
    assert stock[-1] == run["loss"] and all(n <= 1 for u, n in stock.items() if u >= 0)
    assert {str(u): w.hex() for u, w in books.items()} == run["words"]
    for tag, (u, v) in pairs.items():
        assert row["marks"][tag] == [marks[u, v], marks[v, u]]
    return chart, books


def reports(lab, row, chart, books, slow, fast):
    p, h, s, t, x = lab["sites"]
    groups = books[p].split(bytes(range(3)))
    assert not groups[0] and len(groups) > 97
    credit = 0
    for j, group in enumerate(groups[1:97], 1):
        senders = [chart[p][1][k - 3] for k in group if 3 <= k <= 5]
        assert len(senders) == len(group) and senders.count(h) == 1
        for tag, u, pattern in (("PS", s, slow), ("PT", t, fast)):
            if j >= 25:
                assert senders.count(u) == pattern[(j - 25) % len(pattern)]
            if u in senders:
                home, out = row["marks"][tag]
                peer = home[credit + senders.index(u)]
                assert peer > 0 and out[peer - 1] == credit
                if u == t:
                    assert peer == j
        credit += len(group)

    # On the other copy X receives H's credit. H later receives X's.
    out, home = row["marks"]["XH"]
    ordinals = [0]
    previous = 0
    arrivals = []
    for k in books[h]:
        if k < 3:
            continue
        sender = chart[h][1][k - 3]
        q = ordinals[-1] + int(sender == p)
        peer = home[len(ordinals) - 1]
        ordinals.append(q)
        if 24 < q <= 96 and peer > previous:
            assert sender == p and q - ordinals[out[peer - 1]] == 3
            arrivals.append((q, peer))
        previous = peer
    assert len(arrivals) == 9
    assert arrivals[0] == ((25, 9) if lab["width"] == 5 else (31, 11))
    assert all(
        (q, m) == (arrivals[0][0] + 8 * i, arrivals[0][1] + 3 * i)
        for i, (q, m) in enumerate(arrivals)
    )
    return arrivals


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [lab["width"] for lab in labs] == [5, 7]
    for lab in labs:
        base = None
        for offset in (0, 1):
            row = lab["runs"][str(offset)]

            assert set(map(int, row["bills"])) == {
                *range(24, 49),
                49,
                53,
                59,
                67,
                71,
                72,
                89,
                96,
            }

            def price(j):
                return row["bills"][str(j)]["requests"][0].count("1")

            slow, fast = recover({j: price(j) for j in range(24, 49)})
            if offset:
                assert slow == base[0] and fast == base[1][1:] + base[1][:1]
            else:
                base = (slow, fast)
                # Proper subperiods matter. Interchanging two replies preserves every
                # bill and each branch total while changing the predicted inlets.
                a, b = slow * 3, fast * 8
                i = next(k for k in range(24) if a[k] < b[k])
                j = next(k for k in range(24) if a[k] > b[k])
                for k in (i, j):
                    a[k], b[k] = b[k], a[k]
                assert all(a[k] + b[k] == slow[k % 8] + fast[k % 3] for k in range(24))
                assert sum(a) == 9 and sum(b) == 8 and period(a) == period(b) == 24
            assert sum(slow) == 3 and sum(fast) == 1
            assert slow == [0, 0, 1, 0, 0, 1, 0, 1]
            if offset == 0:
                assert fast == ([1, 0, 0] if lab["width"] == 5 else [0, 1, 0])
            predicted = price(48)
            for i in range(48):
                predicted += 2 - slow[i % 8] - fast[i % 3]
                if str(i + 49) in row["bills"]:
                    assert predicted == price(i + 49)
            assert [price(j) for j in (24, 48, 96)] == [71, 102, 164]
            chart, books = audit(lab, row, offset)
            arrivals = reports(lab, row, chart, books, slow, fast)
            print(lab["sites"][0], offset, slow, fast, arrivals[0], predicted)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
