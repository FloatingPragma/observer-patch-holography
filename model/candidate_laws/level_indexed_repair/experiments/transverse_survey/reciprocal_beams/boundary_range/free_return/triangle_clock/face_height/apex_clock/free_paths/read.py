"""Read free, ticket-identified round trips between 9 and 11."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[3]
flight = run_path(str(FREE / "read.py"))
APICES = (9, 11)
RELAY = 2
PORTS = (9, 11, 1)


def signed_histogram(counts, signs):
    groups = [Counter(), Counter()]
    for count, sign in zip(counts, signs, strict=True):
        groups[sign][count] += 1
    assert all(sum(group.values()) == 8 for group in groups)
    return {
        n: groups[1][n] - groups[0][n]
        for n in sorted(groups[0].keys() | groups[1].keys())
        if groups[1][n] != groups[0][n]
    }


def local_echoes(sites, words):
    # Each end numbers tickets on its channel from the start of the same
    # enrolled grant. Relative channel ordinals suffice for this comparison.
    entries, positions = {}, {}
    for home in (RELAY, *PORTS):
        word = bytes.fromhex(words.get(str(home), ""))
        counts, local = Counter(), []
        for byte in word:
            op = byte & 7
            if op < 3:
                edge = home, sites[home]["near"][op]
            else:
                edge = sites[home]["priority"][op - 3], home
            counts[edge] += 1
            local.append((*edge, counts[edge]))
        entries[home] = local
        positions[home] = {ticket: index for index, ticket in enumerate(local)}

    found = Counter()
    relay = entries[RELAY]
    for index in range(len(relay) - 3):
        one, two, three, four = relay[index : index + 4]
        a, b = one[0], two[1]
        if a == b or a not in PORTS or b not in PORTS:
            continue
        if one[1] != RELAY or two[0] != RELAY:
            continue
        if three[:2] != (b, RELAY) or four[:2] != (RELAY, a):
            continue
        # a issues and next receives. b receives and next issues.
        if (
            positions[a][four] == positions[a][one] + 1
            and positions[b][three] == positions[b][two] + 1
        ):
            found[a, b] += 1
    return found


def read(seed, books):
    counts = Counter()
    shortest = {}
    four_per_placement = []
    signs = []
    arms = Counter()
    ports = defaultdict(dict)
    outgoing_at_relay = set()
    shared_witness = None
    overlapping_minima = 0

    for mask in range(16):
        sites = flight["site_books"](seed, mask)
        marks = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)]
        assert marks == [1 - ((mask >> j) & 1) for j in range(4)]
        signs.append(sum(marks) % 2)
        clocks = flight["Reader"](sites)
        free = books[f"{seed}/{mask}"]["flights"]
        assert len(free) == 64
        four_hits = 0
        for grant, words in enumerate(free, 1):
            path, tickets = clocks.read(words, 47)
            for k, (ticket, issue, receipt) in enumerate(tickets):
                owner, side, _ = ticket
                assert owner == path[k] == issue[0]
                assert ports[owner].setdefault(side, path[k + 1]) == path[k + 1]
                if receipt is not None:
                    assert receipt[0] == path[k + 1]
            walked = Counter()
            for i in range(len(path) - 4):
                a, relay1, b, relay2, last = path[i : i + 5]
                if relay1 != RELAY or relay2 != RELAY or a != last or a == b:
                    continue
                walked[a, b] += 1
                # The two issues at 2 surround one intervening receipt and
                # advance by precisely one rotor position on its own book.
                first, second = tickets[i + 1], tickets[i + 3]
                assert second[1][1] == first[1][1] + 2
                assert second[0][1] == (first[0][1] + 1) % 3
                outgoing_at_relay.add((b, a))
                if (a, b) == (11, 9):
                    four_hits += 1
                    # The same grant can give the opposite caller its six-link
                    # minimum, starting at the midpoint of this four-link call.
                    other_end = i + 8
                    if (
                        other_end < len(path)
                        and path[other_end] == 9
                        and 9 not in path[i + 3 : other_end]
                    ):
                        overlapping_minima += 1
                        assert tickets[i + 3][2][2] == tickets[i][1][2] + 1
                        assert tickets[i + 7][2][2] == tickets[i + 2][1][2] + 1
                        if shared_witness is None:
                            shared_witness = dict(
                                mask=mask,
                                grant=grant,
                                path=path[i : other_end + 1],
                                tickets=tickets[i:other_end],
                            )
            assert walked == local_echoes(sites, words)
            arms.update(walked)
            for a, b in ((9, 11), (11, 9)):
                visits = [k for k, h in enumerate(path) if h == a]
                for start, end in zip(visits, visits[1:]):
                    if b not in path[start + 1 : end]:
                        continue
                    assert tickets[end - 1][2][-1] - tickets[start][1][-1] == 1
                    counts[a] += 1
                    if a not in shortest or end - start < shortest[a]["hops"]:
                        shortest[a] = dict(
                            mask=mask,
                            grant=grant,
                            hops=end - start,
                            path=path[start : end + 1],
                            tickets=tickets[start:end],
                        )
        four_per_placement.append(four_hits)
    assert tuple(ports[RELAY][i] for i in range(3)) == PORTS
    assert outgoing_at_relay == {(9, 11), (11, 1), (1, 9)}
    # Recover both three-door lists and each neighbour's full contact list
    # from issues. Rule out a direct link and an alternative three-link path.
    near = {h: set(by_side.values()) for h, by_side in ports.items()}
    assert len(near[9]) == len(near[11]) == 3 and near[9] & near[11] == {2}
    assert 9 not in near[11] and 11 not in near[9]
    assert all(len(near[h]) == 3 for h in near[9] | near[11])
    assert all(not (near[h] & near[11]) for h in near[9])
    assert (shortest[9]["hops"], shortest[11]["hops"]) == (6, 4)
    assert sum(four_per_placement) == arms[11, 9]
    return dict(
        seed=seed,
        grantCount=64 * 16,
        completeSpanningFirstReturns=counts,
        shortestWitnesses=shortest,
        overlappingMinima=overlapping_minima,
        overlappingWitness=shared_witness,
        closedFourHopEchoes={
            f"{a}/{b}": arms[a, b] for a in PORTS for b in PORTS if a != b
        },
        observedPortOrderAt2=PORTS,
        measuredNeighbours={
            h: sorted(near[h]) for h in sorted({9, 11} | near[9] | near[11])
        },
        sourceParity=signs,
        fourHopEchoesAt11ByPlacement=four_per_placement,
        oddMinusEvenMultiplicities=signed_histogram(four_per_placement, signs),
    )


def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--record", action="store_true")
    options = args.parse_args()
    if not __debug__:
        args.error("Assertions required")
    books = flight["load"](FREE / "books.json.gz") | flight["load"](
        FREE / "held-books.json.gz"
    )
    panel = {s: read(s, books) for s in range(1499, 1504)}
    diffs = {s: data["oddMinusEvenMultiplicities"] for s, data in panel.items()}
    assert diffs[1501] == {}
    assert diffs[1499] == {1: 1, 2: -1}
    assert diffs[1502] == diffs[1503] == {1: -1, 2: 1}
    assert panel[1503]["fourHopEchoesAt11ByPlacement"][10:12] == [0, 0]
    assert (
        panel[1503]["overlappingMinima"]
        == panel[1503]["closedFourHopEchoes"]["11/9"]
        == 11
    )
    assert panel[1499]["overlappingMinima"] == 0
    raw = json.dumps(panel, indent=2) + "\n"
    record = HERE / "readings.json"
    if options.record:
        record.write_text(raw)
    assert raw == record.read_text()
    for s, row in panel.items():
        print(s, row["completeSpanningFirstReturns"], row["closedFourHopEchoes"])


if __name__ == "__main__":
    main()
