"""Compare each routed survey beam across the four matched source settings."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parent / "boundary_survey"
sys.path.insert(0, str(SURVEY))
from read_survey import CUT, REGIONS, after_source, analyze, book, load


def readings(region, state, raw):
    paths, records, sends, receipts = analyze(region, state, raw)
    fields = defaultdict(list)
    for entrance, (exit_edge, length, first, last) in sorted(paths.items()):
        route, offsets, dated = [], [], []
        ticket = first
        while True:
            send, hit = records[sends[ticket]], records[receipts[ticket]]
            route.append((send[0], hit[0]))
            dated.append((ticket, send[:3], hit[:3]))

            def local(event):
                home, entry, credit = event[:3]
                opening = state[home]
                return (
                    home,
                    entry - opening["debit"] - opening["credit"],
                    credit - opening["credit"],
                )

            offsets.append((local(send), local(hit)))
            if ticket == last:
                break
            ticket = records[receipts[ticket] + 1][4]
        assert (
            route[0] == entrance and route[-1] == exit_edge and len(route) == length + 1
        )
        for name, value in (
            ("exit", exit_edge),
            ("length", length),
            ("route", tuple(route)),
            ("localOffsets", tuple(offsets)),
            ("datedTickets", tuple(dated)),
        ):
            fields[name].append((entrance, value))
    fields["interiorSuffix"] = [(h, raw[str(h)]) for h in sorted(region)]
    return {key: tuple(value) for key, value in fields.items()}


def classes(arms, field):
    groups = defaultdict(list)
    for mask, data in arms.items():
        groups[data[field]].append(mask)
    return sorted(sorted(group) for group in groups.values())


def first_difference(arms, m1, m2, field):
    for (ent, a), (other, b) in zip(arms[m1][field], arms[m2][field], strict=True):
        assert ent == other
        if a != b:
            first = next(
                i for i, beam in enumerate(arms[m1]["datedTickets"]) if beam[0] == ent
            )
            return {
                "masks": [m1, m2],
                "field": field,
                "entrance": ent,
                "values": [a, b],
                "datedPaths": [arms[m]["datedTickets"][first][1] for m in (m1, m2)],
            }
    raise ValueError("Selected arms have equal readings")


def clock_pair(seed, masks, states, archive):
    # Within each arm identify two payments by their two local ports.
    # Verify that their directed ticket ordinals are common across arms too.
    questions = ((0, 1, 3), (1, 0, 5), (6, 1, 4))
    pairs, dates = [], {}
    common = None
    for m in masks:
        words = archive[f"{seed}/{m}"]["union"]
        _, records, _, _ = analyze(REGIONS["union"], states[m], words)
        intervals, clocks, tickets = [], [], []
        for h, first, last in questions:
            (a,) = [row for row in records if (row[0], row[3]) == (h, first)]
            (b,) = [row for row in records if (row[0], row[3]) == (h, last)]
            assert a[1] < b[1] and a[2] <= b[2]
            tickets.append((a[4], b[4]))
            clocks.append((a[:3], b[:3]))
            intervals.append(b[2] - a[2])
        if common is None:
            common = tickets
        assert common == tickets
        pairs.append(tuple(intervals))
        dates[str(m)] = clocks
    assert len(set(pairs)) == 4
    for axis in range(3):
        assert sorted(x[axis] for x in pairs[:2]) == sorted(x[axis] for x in pairs[2:])
    product_slopes = {}
    for index, label in ((1, "0x1"), (2, "0x6")):
        products = [row[0] * row[index] for row in pairs]
        product_slopes[label] = str(Fraction(sum(products[:2]) - sum(products[2:]), 2))
    assert product_slopes == (
        {"0x1": "0", "0x6": "1/2"} if seed == 1500 else {"0x1": "-1/2", "0x6": "0"}
    )
    return dict(
        maskOrder=masks,
        observers=[0, 1, 6],
        ticketPairs=common,
        localDates=dates,
        elapsed=pairs,
        productSlope=product_slopes,
    )


def verify():
    archive = load(SURVEY / "books.json.gz")
    result = {}
    for seed, masks in ((1500, (6, 15, 7, 14)), (1501, (0, 9, 1, 8))):
        source = load(
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): row for h, row in source["sites"].items()}
        mount, states = {}, {}
        for name, region in REGIONS.items():
            arms = {}
            for m in masks:
                source_words = source["modes"]["location"]["runs"][str(m)]["words"]
                st = after_source(sites, book(source_words))
                states[m] = st
                arms[m] = readings(region, st, archive[f"{seed}/{m}"][name])
            groups = {key: classes(arms, key) for key in arms[masks[0]]}
            assert groups["length"] == groups["route"]
            if seed == 1500:
                expected = {"A": [[6, 7], [14, 15]], "B": [[6, 14], [7, 15]]}.get(
                    name, [[6], [7], [14], [15]]
                )
            else:
                expected = [[0, 1, 8, 9]] if name == "A" else [[0, 8], [1, 9]]
            assert groups["route"] == groups["interiorSuffix"] == expected
            assert groups["exit"] == (
                [[0, 1, 8, 9]] if (seed, name) == (1501, "tree") else expected
            )
            mount[name] = {"classes": groups}
            if seed == 1501 and name == "A":
                # One complete all-setting invariant, expressed as an explicit
                # entrance-by-entrance directed itinerary and issue count.
                mount[name]["sharedItineraries"] = [
                    dict(entrance=e, path=path, interiorIssues=len(path) - 1)
                    for e, path in arms[0]["route"]
                ]
            if seed == 1501 and name == "union":
                assert groups["localOffsets"] == [[0], [1], [8], [9]]
                diff = first_difference(arms, 0, 8, "localOffsets")
                assert arms[0]["route"] == arms[8]["route"]
                mount[name]["dateControl"] = diff
            if seed == 1500 and name == "union":
                mount[name]["lengthControl"] = first_difference(arms, 6, 7, "length")
        mount["threeLocalClocks"] = clock_pair(seed, masks, states, archive)
        result[str(seed)] = mount
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(verify(), separators=(",", ":")) + "\n"
    path = HERE / "routed.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print("All 40 first-exit maps, path lengths and local timing vectors verified.")
