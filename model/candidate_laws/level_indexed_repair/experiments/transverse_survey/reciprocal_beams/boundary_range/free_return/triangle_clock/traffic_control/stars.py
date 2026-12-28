"""Withhold every link to a named clock and account separately for outside traffic."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
from struct import iter_unpack
import sys

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parent
sys.path.insert(0, str(CLOCK))
from read_triangle import load, site_books  # noqa: E402

OWNERS = (13, 47, 51)
OP = bytes(i & 7 for i in range(256))
SENDS = bytes(range(3))
GETS = bytes(range(3, 6))


def enroll(sites):
    stars = {}
    for h in OWNERS:
        neighbors = sites[h]["near"]
        assert len(set(neighbors)) == 3 and all(v in sites for v in neighbors)
        local = []
        for v in neighbors:
            s = sites[v]
            assert h in s["near"] and set(neighbors).isdisjoint(s["near"])
            assert set(s["priority"]) == set(s["near"])
            outer = [(q, 3 + j) for j, q in enumerate(s["priority"]) if q != h]
            local.append((v, s["near"].index(h), outer))
        stars[h] = local
    return stars


def mismatch(start, end, toward):
    partial = (end - start) % 3
    return 3 * int((toward - start) % 3 < partial) - partial


def endpoint(start, remaining):
    if not remaining:
        return start
    assert all(op in SENDS for op in remaining)
    return (remaining[-1] + 1) % 3


def three_witnesses(stars, sites, hands, books):
    """Each forecast uses only three observers and the six incoming outer edges."""
    forecasts = {}
    for h, neighbors in stars.items():
        boundary = corrections = 0
        trits = []
        for v, toward, outside in neighbors:
            raw = books.get(v, b"")
            # The researcher extracts the last ready door from the local issue
            # word. Only its endpoint is disclosed, never a count through h.
            end = endpoint(hands[v], raw.translate(None, GETS))
            difference = mismatch(hands[v], end, toward)
            corrections += difference
            trits.append(difference)
            for outer, incoming in outside:
                entering = raw.count(incoming)
                # All six entering counts have independent bilateral witnesses.
                assert sites[outer]["near"].count(v) == 1
                assert (
                    books.get(outer, b"").count(sites[outer]["near"].index(v))
                    == entering
                )
                boundary += entering
        forecasts[h] = dict(
            external=boundary, phase=trits, twicePredicted=boundary + corrections
        )
    for v in hands:
        hands[v] = endpoint(hands[v], books.get(v, b"").translate(None, GETS))
    return forecasts


def reveal(forecasts, counts):
    return tuple(2 * counts[h] - forecasts[h]["twicePredicted"] for h in OWNERS)


def members(stars, donor, amount):
    return tuple(
        amount * int(donor == h or any(donor == v for v, _, _ in stars[h]))
        for h in OWNERS
    )


def count_flights():
    raw = load(CLOCK.parent / "books.json.gz") | load(
        CLOCK.parent / "held-books.json.gz"
    )
    groups = {}
    possible = defaultdict(dict)
    witness = None
    for key, arm in raw.items():
        seed, mask = map(int, key.split("/"))
        sites = site_books(seed, mask)
        stars = enroll(sites)
        hands = {v: sites[v]["hand"] for n in stars.values() for v, _, _ in n}
        totals = groups.setdefault(seed, Counter())
        for rank, words in enumerate(arm["flights"], 1):
            books = {int(k): bytes.fromhex(v).translate(OP) for k, v in words.items()}
            seen = three_witnesses(stars, sites, hands, books)
            counts = {h: len(books.get(h, b"").translate(None, SENDS)) for h in OWNERS}
            assert reveal(seen, counts) == members(stars, 47, 1) == (0, 1, 0)
            totals["allThreeCorrect"] += 1
            for h in OWNERS:
                totals[f"phaseBlindIncorrectAt{h}"] += 2 * counts[h] != seen[h][
                    "external"
                ] + (h == 47)
            if seed == 1503:
                # Retrospective same ordinal, same two reference clocks test.
                pair = (rank, counts[13], counts[47])
                row = dict(mask=mask, at51=counts[51], shellAt51=seen[51])
                variants = possible[pair]
                for other in variants.values():
                    gap = abs(other["at51"] - row["at51"])
                    if gap and (witness is None or witness["difference"] < gap):
                        witness = dict(
                            grant=rank,
                            at13=counts[13],
                            at47=counts[47],
                            difference=gap,
                            placements=[other, row],
                        )
                variants[counts[51]] = row
    assert witness and sum(x["allThreeCorrect"] for x in groups.values()) == 5120
    return groups, witness


def read_switch():
    raw = load(CLOCK / "switch-books.json.gz")["202"]
    sites = {int(h): s for h, s in raw["sites"].items()}
    stars = enroll(sites)
    results = {}
    for order, blocks in raw["books"].items():
        hands = {v: sites[v]["hand"] for n in stars.values() for v, _, _ in n}
        output = []
        total = Counter()
        for i, block in enumerate(blocks):
            donor = (13, 47)[i // 2] if order == "ab" else (47, 13)[i // 2]
            books = {int(k): bytes.fromhex(v).translate(OP) for k, v in block.items()}
            seen = three_witnesses(stars, sites, hands, books)
            counts = {h: len(books.get(h, b"").translate(None, SENDS)) for h in OWNERS}
            answer = reveal(seen, counts)
            assert answer == members(stars, donor, 64)
            output.append(
                dict(owners=counts, neighborReports=seen, inferredFunding=answer)
            )
            total.update(dict(zip(OWNERS, answer, strict=True)))
        assert [total[h] for h in OWNERS] == [128, 128, 0]
        results[order] = output
    return results


def panels():
    source = CLOCK / "resistance"
    panel = load(source / "panel-books.json.gz")
    reference = load(source / "measured-books.json.gz")
    membership, checks = {}, Counter()
    for key, arm in panel.items():
        seed, mask = map(int, key.split("/"))
        sites = site_books(seed, mask)
        homes = sorted(sites)
        index = {h: i for i, h in enumerate(homes)}
        stars = enroll(sites)
        for donor_key, exposures in arm.items():
            donor = int(donor_key)
            signature = members(stars, donor, 1)
            assert membership.setdefault(donor, signature) == signature
            for number, raw in exposures.items():
                amount = int(number)
                base = bytes.fromhex(
                    reference[f"{seed}/0"][donor_key][number]["issuesU16LE"]
                )
                delta = bytes.fromhex(raw["deltaIssuesI16LE"])
                counts = [
                    x + y
                    for (x,), (y,) in zip(
                        iter_unpack("<H", base), iter_unpack("<h", delta), strict=True
                    )
                ]
                forecast = {}
                for h, near in stars.items():
                    exterior = turns = 0
                    for v, toward, outer in near:
                        first = sites[v]["hand"]
                        end = (first + counts[index[v]]) % 3
                        turns += mismatch(first, end, toward)
                        for who, _ in outer:
                            # The remote payer's ordinary cycle records how
                            # many it sent through this exterior cut contact.
                            paid = counts[index[who]]
                            side = sites[who]["near"].index(v)
                            exterior += paid // 3 + int(
                                (side - sites[who]["hand"]) % 3 < paid % 3
                            )
                    forecast[h] = dict(twicePredicted=exterior + turns)
                actual = {h: sum(raw["clockPorts"][str(h)][3:]) for h in OWNERS}
                assert reveal(forecast, actual) == tuple(amount * v for v in signature)
                checks[f"{seed}/{amount}"] += 1
    return membership, checks


def run():
    groups, witness = count_flights()
    membership, controls = panels()
    return dict(
        threeStars=OWNERS,
        singleFlights=groups,
        heldPair=witness,
        switchedSource=read_switch(),
        perDonorMembership=membership,
        panelCounts=controls,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    path = HERE / "star-readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "All three local clock predictions, switched donors and twelve-site controls replay."
    )
