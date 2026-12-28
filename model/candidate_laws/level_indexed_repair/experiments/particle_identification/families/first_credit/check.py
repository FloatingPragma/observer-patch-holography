"""Score the first funded arrival using the receiver's prefix and a separate fork report."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from graphlib import TopologicalSorter
from itertools import permutations
from pathlib import Path
import gzip
import json

GUIDE = Path(__file__).resolve().parents[2] / "energy" / "guide_balance"
CAPTURE = 1841
FORK = 1960


def archive(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def assignments(pages, chart, donors):
    """Match actual tickets. Move only available excess grants through those events."""
    parents, issued, received = {}, {}, {}
    sent, got = Counter(), Counter()
    for address, raw in pages.items():
        u = int(address)
        for i, w in enumerate(bytes.fromhex(raw), 1):
            k, mark = w % 8, w // 8
            assert k < 6
            outgoing = k < 3
            v = chart[address][0 if outgoing else 1][k if outgoing else k - 3]
            edge = (u, v) if outgoing else (v, u)
            counts = sent if outgoing else got
            endpoints = issued if outgoing else received
            counts[edge] += 1
            endpoints[(*edge, counts[edge])] = ((u, i), mark)
            parents[u, i] = [(u, i - 1)] if i > 1 else []
    assert issued.keys() == received.keys()
    move = {}
    for ticket, (issue, mark) in issued.items():
        receipt, delivered = received[ticket]
        assert mark == delivered
        parents[receipt].append(issue)
        move[issue] = (issue[0], ticket)
        move[receipt] = (ticket, -receipt[1] if receipt[0] == CAPTURE else receipt[0])

    # The serial release is made at donor version zero. Its first entry is an
    # issue, so the grant can only leave on or after that entry in these books.
    assert all(move[u, 1][0] == u for u in donors)
    positions = {donors}
    for event in TopologicalSorter(parents).static_order():
        before, after = move[event]
        positions = {
            state[:i] + (after,) + state[i + 1 :]
            for state in positions
            for i, location in enumerate(state)
            if location == before
        }
        assert positions
    [order] = {tuple(donors[state.index(-i)] for i in (1, 2)) for state in positions}
    past = set()
    pending = [(CAPTURE, 1)]
    while pending:
        e = pending.pop()
        if e not in past:
            past.add(e)
            pending.extend(parents[e])
    return order, past


def heard(pages, chart, u):
    sides = chart[str(u)][1]
    return [
        (sides[w % 8 - 3], w // 8) for w in bytes.fromhex(pages[str(u)]) if w % 8 >= 3
    ]


@dataclass
class Shot:
    guide: str
    case: str
    jointly: bool
    fourth_inlet: bool
    first: tuple
    second: tuple
    truth: tuple
    fork_payer: int
    past: set
    blank: tuple
    joined: tuple


def score(rows, reader):
    bins = defaultdict(Counter)
    for row in rows:
        bins[reader(row)][row.truth[0]] += 1
    components = [{u} for u in set.union(*(set(row) for row in bins.values()))]
    for donors in bins.values():
        touch = [part for part in components if part.intersection(donors)]
        components = [part for part in components if part not in touch] + [
            set.union(*touch)
        ]
    return sum(max(counts.values()) for counts in bins.values()), components


def decoder(first, standard, first_payers, four):
    """The first mark is a solo mark or a union. Predict without the funding truth."""
    payer, mark = first
    singles = [d for d, (v, m) in standard.items() if (v, m) == (payer, mark)]
    options = set(singles)
    for first_donor, other in permutations(standard, 2):
        v, a = standard[first_donor]
        w, b = standard[other]
        # In a joint release both donors exchange their solo exits.
        if (
            v != w
            and w == payer
            and payer in first_payers[frozenset((v, w))]
            and a | b == mark
            and ((328 in (v, w)) == four)
        ):
            options.add(first_donor)
    assert len(options) == 1
    return options.pop()


def main():
    records = archive(GUIDE / "reactions/in_flight/donor_readout/books.json.gz")
    funding = archive(GUIDE / "books.json.gz")
    chart = json.loads((GUIDE / "aperture.json").read_text())
    standard = {}
    for case, entry in funding["short"]["cases"].items():
        if case.startswith("solo/"):
            ((d,),) = entry["funding"]
            [standard[d]] = heard(records["short"]["coded"][case], chart, CAPTURE)
    assert len(standard) == 6 and {v for v, _ in standard.values()} == {1846, 1888, 328}
    # Calibrate the possible first payers per inlet pair on the older unmarked
    # aperture. The decoder then gets neither a second receipt nor the guide name.
    first_payers = defaultdict(set)
    for guide in funding.values():
        for original in guide["cases"].values():
            if len(original["funding"]) != 1 or len(original["funding"][0]) != 2:
                continue
            pair = frozenset(standard[d][0] for d in original["funding"][0])
            first_word = bytes.fromhex(original["pages"][str(CAPTURE)])[0]
            first_payers[pair].add(chart[str(CAPTURE)][1][first_word % 8 - 3])
    assert len(first_payers) == 3
    rows = []
    for guide, group in records.items():
        for case, entry in funding[guide]["cases"].items():
            donors = tuple(sorted(d for batch in entry["funding"] for d in batch))
            if len(donors) != 2:
                continue
            pages = group["coded"][case]
            order, past = assignments(pages, chart, donors)
            assert bytes.fromhex(pages[str(FORK)])[0] % 8 >= 3
            first, second = heard(pages, chart, CAPTURE)
            assert len(bytes.fromhex(pages[str(CAPTURE)])) == 2
            for variant in ("joined", "blank"):
                altered = group[variant][case]
                assert altered.keys() == pages.keys()
                assert all(
                    [w % 8 for w in bytes.fromhex(raw)]
                    == [w % 8 for w in bytes.fromhex(altered[k])]
                    for k, raw in pages.items()
                )
            rows.append(
                Shot(
                    guide,
                    case,
                    len(entry["funding"]) == 1,
                    any(standard[d][0] == 328 for d in donors),
                    first,
                    second,
                    order,
                    heard(pages, chart, FORK)[0][0],
                    past,
                    heard(group["blank"][case], chart, CAPTURE)[0],
                    heard(group["joined"][case], chart, CAPTURE)[0],
                )
            )
    joint = [r for r in rows if r.jointly]
    serial = [r for r in rows if not r.jointly]
    assert (len(joint), len(serial)) == (24, 48)

    def local(r):
        return r.guide, r.first

    assert score(joint, local) == (16, [set(standard)])
    assert score(joint, lambda r: r.first) == (16, [set(standard)])
    assert score(serial, local)[0] == 48
    for guide, donors in (
        ("short", {1875, 1977, 2011, 2027}),
        ("long", {1835, 1875, 1913, 1977}),
    ):
        assert score([r for r in joint if r.guide == guide], local) == (8, [donors])
    for mode in ("blank", "joined"):

        def read(r):
            return r.guide, getattr(r, mode)

        assert score(joint, read) == (8, [set(standard)])
        assert score(serial, read)[0] == 24

    # Equal first receipts suffice for the five edges of a spanning tree.
    for g, payer, mark, x, y in (
        ("short", 1888, 7, 2027, 1875),
        ("short", 1888, 11, 2027, 1977),
        ("short", 1888, 13, 2011, 1977),
        ("long", 1846, 7, 1835, 1875),
        ("long", 1846, 11, 1913, 1977),
    ):
        hits = [r for r in joint if r.guide == g and r.first == (payer, mark)]
        assert {r.truth[0] for r in hits} == {x, y}
        print(g, payer, mark, [(r.case, r.truth[0]) for r in hits])

    assert all(r.fork_payer in (1967, 1873) for r in rows)
    assert all((r.fork_payer == 1967) == r.fourth_inlet for r in joint)
    assert sum((FORK, 1) in r.past for r in joint) == 20
    assert {
        (r.guide, r.case.split("/")[0]) for r in joint if (FORK, 1) not in r.past
    } == {("short", "0,2")}
    assert set.intersection(*({u for u, _ in r.past} for r in joint)) == {CAPTURE}
    for r in rows:
        assert decoder(r.first, standard, first_payers, r.fourth_inlet) == r.truth[0]
        assert (
            decoder(r.first, standard, first_payers, r.fork_payer == 1967) == r.truth[0]
        )
        assert (
            decoder(r.first, standard, first_payers, 328 in (r.first[0], r.second[0]))
            == r.truth[0]
        )
    print("First-credit donor: joint 16/24, serial 48/48. Compared fork report: 72/72.")
    print("1960's first event in the first capture's ticket past: 20/24 joint.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
