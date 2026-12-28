"""Reconstruct local service prices at the two archived source-order gates."""

from collections import Counter, defaultdict
from dataclasses import dataclass
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Reading:
    stock: int
    hand: int
    debit: int
    credit: int
    issued: tuple
    prices: tuple


def prices(stock, hand):
    """Minimum added units for each outgoing slot while recipients hold."""
    forecast = tuple(max(0, 1 + (k - hand) % 3 - (stock - 1)) for k in range(3))
    seen = {}
    for grant in range(4):
        available, slot = stock + grant, hand
        while available > 1 and len(seen) < 3:
            seen.setdefault(slot, grant)
            available -= 1
            slot = (slot + 1) % 3
    assert tuple(seen[k] for k in range(3)) == forecast
    return forecast


def reconstruct(sites, sink, deposits, books):
    out, sent, received, exits = {}, defaultdict(list), defaultdict(list), []
    for h, row in sites.items():
        words = books.get(h, b"")
        hand = row["hand"]
        outgoing = [0, 0, 0]
        incomes = 0
        for word in words:
            kind = word % 8
            if kind < 3:
                assert kind == hand
                hand = (hand + 1) % 3
                outgoing[kind] += 1
                if row["near"][kind] == sink:
                    exits.append((h, kind, row["sent"][kind] + outgoing[kind]))
                else:
                    sent[h, kind].append(word >> 3)
            else:
                assert 3 <= kind < 6
                payer = row["priority"][kind - 3]
                back = sites[payer]["near"].index(h)
                received[payer, back].append(word >> 3)
                incomes += 1
        stock = 1 + deposits.count(h) + incomes - sum(outgoing)
        assert stock >= 1
        out[h] = Reading(
            stock,
            hand,
            row["debit"] + sum(outgoing),
            row["credit"] + incomes,
            tuple(a + n for a, n in zip(row["sent"], outgoing, strict=True)),
            prices(stock, hand),
        )
    assert sent == received
    assert sum(r.stock - 1 for r in out.values()) + len(exits) == len(deposits)
    return out, sorted(exits)


def decode(arm):
    return {int(h): bytes.fromhex(words) for h, words in arm.items()}


def compare(base, codes, deposits):
    sites = {int(h): row for h, row in base["sites"].items()}
    states, exits = zip(
        *(
            reconstruct(sites, base["sink"], deposit, code)
            for deposit, code in zip(deposits, codes, strict=True)
        ),
        strict=True,
    )
    a, b = states
    diff = Counter(
        {
            field: sum(getattr(a[h], field) != getattr(b[h], field) for h in sites)
            for field in Reading.__dataclass_fields__
        }
    )
    # Only the three-bit direction and slot of each paid entry are used here.
    diff["prior"] = sum(
        [w % 8 for w in codes[0].get(h, b"")] != [w % 8 for w in codes[1].get(h, b"")]
        for h in sites
    )
    return states, exits, diff


def verify():
    def load(path):
        return json.loads(gzip.decompress(path.read_bytes()))

    base = load(HERE.parent / "books.json.gz")
    matched = load(HERE / "books.json.gz")
    assert base.keys() == matched.keys() == {"1500", "1501", "1502", "1503"}
    expected = {"1500": (13, 8), "1501": (49, 6), "1502": (140, None), "1503": (2, 1)}
    for seed, opening in sorted(base.items()):
        arms = [opening["arms"][k] for k in ("4", "6")]
        assert len(opening["sites"]) == 6426
        _, _, start = compare(opening, ({}, {}), ((4,), (6,)))
        assert start == Counter(stock=2, prices=2)
        early = [decode(arm["atAdmission"]) for arm in arms]
        states, early_exits, first = compare(opening, early, ((4, 6), (4, 6)))
        assert first["prices"] == expected[seed][0]
        print(
            seed,
            "second admission",
            dict(first),
            "boundary",
            early_exits,
            "45",
            [s[45] for s in states],
            "66",
            [s[66] for s in states],
        )
        if seed == "1500":
            assert opening["sites"]["45"]["near"] == [66, 68, 26]
            assert [(s[45].credit, s[45].prices) for s in states] == [
                (1908, (1, 2, 3)),
                (1907, (2, 3, 1)),
            ]
            assert states[0][66] == states[1][66]
        if not matched[seed]["enrolled"]:
            assert seed == "1502" and all(not arm["eligible"] for arm in arms)
            continue
        books = [decode(matched[seed]["arms"][k]["source"]) for k in ("4", "6")]
        states, exits, diff = compare(opening, books, ((4, 6), (4, 6)))
        assert diff == Counter(prior=expected[seed][1])
        assert exits[0] == exits[1] and len(exits[0]) == 1
        holder = matched[seed]["enrolled"][0]
        assert [h for h, r in states[0].items() if r.stock > 1] == [holder]
        source_dates = []
        for k, book in zip((4, 6), books, strict=True):
            row = opening["sites"]["1"]
            i, kind = next((i, w % 8) for i, w in enumerate(book[1], 1) if w % 8 >= 3)
            assert row["priority"][kind - 3] == k
            source_dates.append((row["credit"] + row["debit"] + i, row["credit"] + 1))
        assert source_dates[0] == source_dates[1]
        print(
            seed,
            "matched",
            dict(diff),
            "holder",
            holder,
            states[0][holder].prices,
            "boundary",
            exits[0],
            "1 first heard different payers at",
            source_dates[0],
        )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Receipt verification requires assertions")
    verify()
