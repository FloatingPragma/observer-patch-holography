"""Recover each job price, refusal, local date and first payer from native books."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKET = HERE.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def join(*books):
    result = {}
    for book in books:
        for h, delta in book.items():
            result[h] = result.get(h, "") + delta
    return result


def ticket(book, chart, payer):
    outs = bytes.fromhex(book[str(payer)])
    assert len(outs) == 1 and outs[0] % 8 < 3
    v = chart[str(payer)][0][outs[0] % 8]
    assert set(book) == {str(payer), str(v)}
    (entry,) = bytes.fromhex(book[str(v)])
    assert entry >> 3 == outs[0] >> 3 and 3 <= entry % 8 < 6
    assert chart[str(v)][1][entry % 8 - 3] == payer
    return v


def menu(turn, u, chart, rounds=1):
    price = 0
    quotes = {}
    assert len(turn) == 3 * rounds
    order = []
    for offers in turn:
        assert [status for status, _ in offers] == [8] * (len(offers) - 1) + [0]
        assert all(not book for _, book in offers[:-1])
        # The operator buys one new grant per refusal. A successful sale has
        # an independently checked incoming receipt at the named payee.
        price += len(offers) - 1
        v = ticket(offers[-1][1], chart, u)
        order.append(v)
        quotes[v] = price
    assert order == order[:3] * rounds
    assert set(quotes) == set(chart[str(u)][0])
    return quotes


def check():
    data = load(HERE / "books.json.gz")
    old = load(PACKET / "books.json.gz")
    tagged = load(PACKET / "tagged_hit/books.json.gz")
    assert data["sites"] == old["sites"] == tagged["sites"]
    sites = data["sites"]
    ring = sites[:6]
    results = Counter()
    controls = Counter()
    all_panels = {}
    bills = {}
    paid_jobs = fixed_grants = rejects = joint_cases = 0
    for key, row in data["cases"].items():
        i, priority, ink, arm = key.split("/")
        i = int(i)
        s, a, x, y = (ring[(i + j) % 6] for j in range(4))
        prev = ring[(i - 1) % 6]
        rs, ra, rx = (sites[6 + (i + j) % 6] for j in range(3))
        ch = data["chart"][priority]
        old_shot = old["rows"][f"{i}/2/{'both' if arm == 'packet' else 'bypass'}"]
        gifts = [a, a, s, s] if arm == "packet" else [ra, s, rs, prev]
        assert row["prepGrants"] == gifts == old_shot["grants"]
        if arm == "packet":
            assert row["launch"] == s and [ticket(d, ch, u) for d, u in
                                            zip(row["approach"], (s, a), strict=True)] == [a, x]
        else:
            assert row["launch"] == x and not row["approach"] and not row["prep"]
        assert ticket(row["outward"], ch, x) == y
        assert ticket(row["returning"], ch, y) == x
        assert (row["substituteGrant"], row["supportGrant"]) == (x, y)
        assert row["supportedTicket"] == row["returning"]
        assert join(*row["approach"], row["outward"], row["returning"]) == row["fullPrefix"]
        if priority == "0" and ink == "plain":
            assert row["prep"] == join(*old_shot["prep"])
            flight = old_shot["science" if arm == "packet" else "localX"]
            n = 4 if arm == "packet" else 2
            assert row["fullPrefix"] == flight["cuts"][n]["book"]
        if i == 5 and arm == "packet":
            # Reproduce the tagged impact experiment through its first outbound
            # science job, up to (but excluding) that other experiment's hit.
            original = tagged["rows"][f"{priority}/0/rim/early-exit/{ink}"]
            assert row["prep"] == original["prep"]
            assert row["approach"][0] == original["approach"]
            prefix = join(row["approach"][1], row["outward"])
            assert all(original["intake"][h].startswith(v) for h, v in prefix.items())
            assert sum(len(v) for v in original["intake"].values()) == sum(map(len, prefix.values())) + 4
        prices, combined = {}, {}
        for cut, sample in row["samples"].items():
            xclock = {"ready": 0, "arrival": 0, "out": 0, "return": 1, "substitute": 0, "supported": 1}[cut]
            if arm == "packet" and cut != "ready":
                xclock += 1
            assert sample["clocks"] == [xclock, int(cut not in ("ready", "arrival"))]
            prices[cut] = [menu(turn, u, ch) for turn, u in zip(sample["shop"], (x, y), strict=True)]
            assert sample["jointGrant"] == y
            first = ticket(sample["first"], ch, y)
            assert first == next(iter(prices[cut][1]))
            # The next bank actually uses that payment. Its complete bill
            # includes one grant supplied at Y, and each unsuccessful X bid.
            combined[cut] = {v: price + 1 for v, price in
                             menu(sample["jointSales"], x, ch, rounds=2).items()}
            for v, price in prices[cut][0].items():
                assert combined[cut][v] == 1 + price + 3 - int(first == x)
            joint_cases += 1
            fixed_grants += 1
            paid_jobs += 1
            for turn in (*sample["shop"], sample["jointSales"]):
                paid_jobs += len(turn)
                rejects += sum(len(attempts) - 1 for attempts in turn)
        # Other settings preserve every fee and paid destination, including the
        # order of the three jobs, even when their real marks and clocks differ.
        normalized = {cut: [list(p.items()) for p in shop] for cut, shop in prices.items()}
        assert all_panels.setdefault(i, normalized) == normalized
        baseline = prices["ready"]
        assert next(iter(baseline[0])) == y and next(iter(baseline[1])) == x
        for cut, (xprice, yprice) in prices.items():
            xp = baseline[0][rx] - xprice[rx]
            yp = int(next(iter(yprice)) == x) - 1
            swap = baseline[0][y] - xprice[y]
            expected = {"ready": (0, 0, 0), "arrival": (1, 0, 1), "out": (1, 0, -2),
                        "return": (2, -1, -1), "substitute": (2, 0, -1), "supported": (2, -1, -1)}
            assert (xp, yp, swap) == expected[cut]
            assert combined["ready"][rx] - combined[cut][rx] == xp + yp
            assert combined["ready"][y] - combined[cut][y] == swap + yp
            bill = (combined[cut][rx], combined[cut][y], yprice[x])
            assert bills.setdefault(cut, bill) == bill
            results[(cut, xp, yp, swap)] += 1
        for v in ch[str(x)][0]:
            assert prices["out"][0][v] - prices["return"][0][v] == 1
            assert prices["return"][0][v] == prices["substitute"][0][v] == prices["supported"][0][v]
        # Local and replenished-return controls have identical X and Y stock
        # quotes; Y's first payee and the price of delivery to X distinguish them.
        assert min(prices["substitute"][1].values()) == min(prices["supported"][1].values()) == 0
        assert prices["substitute"][1][x] == 0 and prices["supported"][1][x] == 2
        controls[i] += 1
    assert controls == {1: 12, 3: 12, 5: 12}
    assert len(data["cases"]) == 36
    return dict(configurations=36, packet=18, cuts=len(results), rows=results,
                jobs=paid_jobs, funds=rejects + fixed_grants, refusals=rejects,
                individual=joint_cases * 2, joint=joint_cases, bills=bills)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = check()
    print(result)
