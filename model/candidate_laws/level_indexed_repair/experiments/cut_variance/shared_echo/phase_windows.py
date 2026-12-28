"""Bound the timing resolution of the 45/66 projection without synchronizing clocks."""

import gzip
import json
import sys
from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check import prior  # noqa: E402


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def compare(books, width, strict=False):
    """Construct increasing event dates in the specified bins of the two observers."""
    # Units here are an arbitrary common scale for this existence witness.
    # The half-tick origin difference is fitted. It is not a measured offset.
    reference = {45: (1909, 0), 66: (1945, Fraction(1, 2))}
    local_lower = {}
    parents = {}
    contacts = {}
    for home, rows in books.items():
        previous = None
        anchor, offset = reference[home]
        for entry, credit, action, peer, identity, mask in rows:
            event = (home, entry)
            assert event not in parents
            parents[event] = [] if previous is None else [previous]
            local_lower[event] = credit - anchor + offset
            if peer in books:
                ends = contacts.setdefault(tuple(identity), {})
                assert action not in ends
                ends[action] = (event, credit, mask)
            previous = event

    for ends in contacts.values():
        issued, _, payload = ends["send"]
        received, _, delivered = ends["receive"]
        assert delivered == payload
        parents[received].append(issued)

    # A projection retains each complete local order and every direct common
    # ticket. Histories at third-party homes are outside this timing test.
    dates = {}
    order = list(TopologicalSorter(parents).static_order())
    for event in order:
        dates[event] = max([local_lower[event]] + [dates[p] for p in parents[event]])
        assert dates[event] <= local_lower[event] + Fraction(1, 2)

    if strict:
        assert width > Fraction(1, 2)
        increment = (width - Fraction(1, 2)) / (1 + len(order))
        for rank, event in enumerate(order, start=1):
            dates[event] += rank * increment
            assert all(dates[p] < dates[event] for p in parents[event])
    assert all(local_lower[e] <= t <= local_lower[e] + width for e, t in dates.items())
    return contacts, len(order)


def main():
    arms = unpack(HERE / "books.json.gz")
    relay = unpack(HERE.parent / "shared" / "relay-books.json.gz")
    sites = {
        int(h): v
        for h, v in unpack(HERE.parent / "books-202-1500.json.gz")["sites"].items()
    }
    count = 0
    for label, powers in arms.items():
        mode, setting = label.split("/")
        words = relay[mode][int(setting)]
        for extra, arm in powers.items():
            books = {
                home: prior(words, home, sites) + arm[key]
                for home, key in ((45, "home"), (66, "end"))
            }
            contacts, n = compare(books, Fraction(1, 2))
            assert compare(books, Fraction(51, 100), strict=True) == (contacts, n)
            if extra == "0":
                # 45 → 66, then 66 → 45, then the next 45 → 66.
                trip = [(45, 0, 639), (66, 2, 651), (45, 0, 640)]
                observed = [
                    (contacts[t]["send"][1], contacts[t]["receive"][1]) for t in trip
                ]
                assert observed == [(1911, 1946), (1948, 1912), (1914, 1949)]
            count += 1
    assert count == 18
    print("All 18 two-observer projections admit half-credit bins with ties.")
    print("At width 0.51 credits, the same rates and origins admit strict order.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification needs assertions")
    main()
