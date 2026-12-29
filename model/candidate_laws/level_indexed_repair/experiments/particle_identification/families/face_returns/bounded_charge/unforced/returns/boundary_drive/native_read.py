"""Score the external drives from local issued and spent receipts on the frozen chart."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OUTLET = HERE.parents[2] / "outlet_fraction"
WATCH = (3048, 3225, 3227, 2877)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def verify():
    # Prior independently pinned geometry, collecting doors, and opening hands.
    names, chart, _, _ = run_path(str(OUTLET.parent / "profile.py"))["study"]()
    sites = sorted(chart)
    outlets = [(u, k) for u in sites for k, v in enumerate(chart[u]) if v == 2 * len(names)]
    assert len(sites) == 6426 and len(outlets) == 430
    archive = load(HERE / "books.json.gz")
    assert (archive["level"], archive["placement"], archive["seed"], archive["resident"],
            archive["scale"]) == (202, 1, 1477, 1, 8192)
    assert archive["sites"] == sites
    original = load(OUTLET / "books.json.gz")
    assert original["sites"] == sites and original["hand"] == archive["openingHand"]
    hands = dict(zip(sites, archive["openingHand"], strict=True))
    assert all(h in range(3) for h in hands.values())
    assert archive["addresses"] == {str(u): [str(names[u // 2]), u % 2] for u in WATCH}
    assert set(chart[3048]) == set(WATCH[1:])
    alternating, contiguous = run_path(str(OUTLET / "two_meters/read.py"))["masks"](outlets)
    panels = {"blank": set(), "alternating": alternating, "first-half": contiguous}
    assert set(archive["arms"]) == set(panels)
    results = {}
    for arm, panel in panels.items():
        row = archive["arms"][arm]
        by_site = dict(zip(sites, row["counts"], strict=True))
        closing_hands = dict(zip(sites, row["closingHand"], strict=True))
        assert row["closingStock"] == [1] * len(sites)
        assert set(row["watched"]) == set(map(str, WATCH))
        grant = Counter(u for u, _ in panel)
        partial = 0
        for u, tally in by_site.items():
            assert len(tally) == 6 and all(type(x) is int and x >= 0 for x in tally)
            debit, credit = sum(tally[:3]), sum(tally[3:])
            assert 1 + 8192 * grant[u] + credit - debit == 1
            laps, rem = divmod(debit, 3)
            assert closing_hands[u] == (hands[u] + rem) % 3
            partial += bool(rem)
            for k in range(3):
                assert tally[k] == laps + ((k - hands[u]) % 3 < rem)
            peers = sorted(v for v in chart[u] if v in chart)
            assert not any(tally[3 + len(peers):])
            for slot, v in enumerate(peers):
                assert tally[3 + slot] == by_site[v][chart[v].index(u)]
        collected = sum(by_site[u][k] for u, k in outlets)
        assert row["collected"] == collected == len(panel) * 8192
        sent = {}
        received = {}
        debits = {}
        for u in WATCH:
            book = row["watched"][str(u)]
            stock = book["opening"]
            assert stock == 1 + 8192 * grant[u] and book["closing"] == 1
            hand = hands[u]
            debit = credit = 0
            count = [0] * 6
            peers = sorted(v for v in chart[u] if v in chart)
            for ordinal, word in enumerate(bytes.fromhex(book["words"]), 1):
                k, mark = word & 7, word >> 3
                assert 0 <= k < 6
                count[k] += 1
                if k < 3:
                    assert stock > 1 and k == hand
                    stock -= 1
                    hand = (hand + 1) % 3
                    debit += 1
                    sent.setdefault((u, chart[u][k]), bytearray()).append(mark)
                else:
                    stock += 1
                    credit += 1
                    received.setdefault((peers[k - 3], u), bytearray()).append(mark)
                assert ordinal == debit + credit
            assert count == by_site[u] and (debit, credit) == (book["debit"], book["credit"])
            assert stock == 1 and hand == book["hand"] == closing_hands[u]
            debits[u] = debit
        for v in WATCH[1:]:
            for edge in ((3048, v), (v, 3048)):
                assert sent.get(edge, b"") == received.get(edge, b"")
        delta = tuple(debits[v] - debits[3048] for v in WATCH[1:])
        expected = {
            "blank": (0, 0, 0),
            "alternating": (460, 401, -861),
            "first-half": (-17, 56, -37),
        }
        assert delta == expected[arm]
        results[arm] = tuple(Fraction(d, 3 * 8192) for d in delta)
        print(arm, "debits", [debits[u] for u in WATCH], "differences", delta,
              "scale", 3 * 8192, "incomplete turns", partial,
              "distinct funded workers", len(grant),
              "payments", sum(sum(t[:3]) for t in by_site.values()), "collected", collected)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
