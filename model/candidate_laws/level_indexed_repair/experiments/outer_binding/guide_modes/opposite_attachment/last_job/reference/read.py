"""Check bilateral route tickets, installations, isolated controls and the full science projection."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUYER = 195


def load(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def decode(raw):
    return {int(u): bytes.fromhex(w) for u, w in raw.items()}


def issue(tapes, chart, a, b):
    tapes[a].append(chart[a][0].index(b))
    tapes[b].append(3 + chart[b][1].index(a))


def science_prefix(n, base):
    row = base["cases"][str(n)]
    tapes, chart, curr = decode(row["release"]), base["chart"], Counter()
    site = BUYER
    route, returns = [site], 0
    while returns < 2:
        tag = tapes[site][curr[site]]
        assert tag < 3
        curr[site] += 1
        recipient = chart[str(site)][0][tag]
        ack = tapes[recipient][curr[recipient]]
        assert 3 <= ack < 6 and chart[str(recipient)][1][ack - 3] == site
        curr[recipient] += 1
        site = recipient
        route.append(site)
        returns += site == BUYER
    return route


def installation(n, base, chart, path, receipt, common, initial):
    original = base["cases"][str(n)]
    stock = Counter(base["residents"])
    stock[base["source"]] += n
    hands = Counter(initial)
    for u, tape in decode(original["preparation"]).items():
        for word in tape:
            if word < 3:
                assert hands[u] == word
                hands[u] = (word + 1) % 3
                stock[u] -= 1
            else:
                stock[u] += 1
    assert stock[BUYER] == 2
    grants, catches, books = Counter(), Counter(), defaultdict(bytearray)
    for u, v in zip(path[common:], path[common + 1 :]):
        assert stock[u] in (0, 1)
        if not stock[u]:
            grants[u] += 1
            stock[u] = 1
        while chart[u][0][hands[u]] != v:
            payee = chart[u][0][hands[u]]
            assert payee != BUYER
            grants[u] += 1
            catches[payee] += 1
            issue(books, chart, u, payee)
            hands[u] = (hands[u] + 1) % 3
    assert dict(grants) == {int(u): v for u, v in receipt["grants"].items()}
    assert dict(catches) == {int(u): v for u, v in receipt["scraps"].items()}
    assert books == decode(receipt["books"]) and BUYER not in books
    assert hands[BUYER] == hands[240] == 1
    return sum(grants.values()), sum(catches.values())


def verify(which):
    common = which == "common"
    d, base = load(HERE / (which + ".json")), load(HERE.parent / "level202.json.gz")
    chart = {int(u): c for u, c in d["chart"].items()}
    survey = load(HERE.parents[2] / "level202.json.gz")
    late = load(HERE.parents[1] / "late.json")["202"]
    initial = dict(zip(survey["sites"], late["hands"][:-1], strict=True))
    for u, c in base["chart"].items():
        if int(u) in chart:
            assert c[:2] == chart[int(u)]
    path = d["path"]
    assert len(set(path)) == len(path) == 52 and path[-2:] == [152, 195]
    if common:
        assert path[:2] == [240, 197]
    for dose in (354, 355):
        case = d["cases"][str(dose)]
        cost = installation(
            dose, base, chart, path, case["installation"], common, initial
        )
        assert cost == ((96, 50) if common else (78, 32))
        flight = science_prefix(dose, base)
        assert [i for i, u in enumerate(flight) if i and u == BUYER] == [
            2,
            62 if dose == 354 else 46,
        ]
        assert set(path) & set(flight) == ({240, 195} if common else {195})
        names = (
            ("science", "ordinary", "scienceFirst", "pilotFirst")
            if common
            else ("science", "reference", "both", "blank")
        )
        for name in names:
            ref_on = name not in ("science", "blank")
            sci_on = name not in ("reference", "blank")
            raw = case["arms"][name] if common else case[name]["books"]
            books = decode(raw)
            local = list(books.get(BUYER, b""))
            expected = defaultdict(bytearray)
            if sci_on:
                for u, v in zip(flight, flight[1:]):
                    issue(expected, chart, u, v)
            if ref_on:
                for u, v in zip(path, path[1:]):
                    issue(expected, chart, u, v)
            # At the common receiver, compare separate science and reference projections.
            marker = chart[BUYER][1].index(152) + 3
            if sci_on and ref_on:
                assert local.count(marker) == 1
                assert bytes(x for x in local if x != marker) == bytes(
                    expected[BUYER][:-1]
                )
                expected[BUYER] = bytearray(local)
            assert books == expected
            payers = [chart[BUYER][1][w - 3] for w in local if w >= 3]
            wanted = [240, 242] if sci_on else []
            if ref_on:
                first = name == "pilotFirst" or (
                    dose == 354 and name in ("ordinary", "both")
                )
                wanted.insert(1 if sci_on and first else len(wanted), 152)
            assert payers == wanted
            if not common:
                assert case[name]["buyerPayers"] == payers
        print(which, dose, "all bilateral words and controls match", cost)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for which in ("receipts", "common"):
        verify(which)
