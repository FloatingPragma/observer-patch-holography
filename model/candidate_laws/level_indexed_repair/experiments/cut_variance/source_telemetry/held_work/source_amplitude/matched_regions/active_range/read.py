"""Recover the released identities and their clock readings from bilateral tickets."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "boundary_survey"))
from read_survey import CUT, REGIONS, after_source, book, incidence, load

MASKS = {1501: (0, 9, 1, 8), 1500: (6, 15, 7, 14)}


def receipts(events, h):
    return [e for e in events if e[0] == h and e[3] >= 3]


def compare_registers(prefixes, archived, sites, masks):
    counts = {}
    for name in ("stock", "hand", "mask", "page", "known", "credit", "debit", "sent"):
        rows = []
        for a, b in combinations(masks, 2):
            changed = archived[name][f"{a}/{b}"]
            if name in ("hand", "credit", "debit", "sent", "stock"):
                assert changed == sorted(
                    h for h in sites if prefixes[a][h][name] != prefixes[b][h][name]
                )
            rows.append(len(changed))
        counts[name] = rows
    return counts


def validate_source_decoder(row, surveys, source, sites):
    readings = {}
    for m in range(16):
        source_words = book(source["modes"]["location"]["runs"][str(m)]["words"])
        state = after_source(sites, source_words)
        state = after_source(state, book(surveys[f"1501/{m}"]["union"]))
        words = book(row["runs"][str(m)]["ordinary"])
        events, _, _, _, _, _, _ = incidence(state, words)
        at_credit = {e[2]: e[4] for e in receipts(events, 51)}
        first, second = [at_credit[k] for k in (1754, 1777)]
        report = (first[0] == 72) == (second[0] == 30)
        readings[str(m)] = dict(
            tickets=[list(first), list(second)],
            reportedEven=report,
            agreesWithFourGrantParity=report == (m.bit_count() % 2 == 0),
        )
    return readings


def read():
    released = load(HERE / "books.json.gz")
    surveys = load(HERE.parents[1] / "boundary_survey/books.json.gz")
    result = {}
    for seed, masks in MASKS.items():
        row = released[str(seed)]
        source = load(
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): v for h, v in source["sites"].items()}
        region = REGIONS["union"]
        sponsors = {v for h in region for v in sites[h]["near"] if v not in region}
        assert source["sink"] not in sponsors and len(sites) == 6426
        arms, starts = {}, {}
        payer_lists = {}
        for m in masks:
            bare = book(source["modes"]["location"]["runs"][str(m)]["words"])
            state = after_source(sites, bare)
            suffix = book(surveys[f"{seed}/{m}"]["union"])
            state = after_source(state, suffix)
            state = {
                h: dict(
                    r,
                    stock=1
                    + 3 * (h in sponsors)
                    + sum(1 if (x & 7) >= 3 else -1 for x in suffix.get(h, b"")),
                )
                for h, r in state.items()
            }
            starts[m] = state
            arm = {}
            first_tickets = None
            for mode in ("ordinary", "serial"):
                words = book(row["runs"][str(m)][mode])
                events, _, _, sends, hits, _, _ = incidence(state, words)
                assert all(
                    state[h]["stock"]
                    + sum(1 if (x & 7) >= 3 else -1 for x in words.get(h, b""))
                    == 1
                    for h in sites
                )
                if first_tickets is None:
                    first_tickets = set(sends)
                assert set(sends) == first_tickets
                observations = {}
                for home in (15, 30, 51):
                    ranks = receipts(events, home)
                    payers = [e[4][0] for e in ranks]
                    payer_lists[m, mode, home] = payers
                    interesting = (34,) if home in (15, 30) else (21, 44)
                    observations[str(home)] = dict(
                        total=len(payers),
                        openingCredit=state[home]["credit"],
                        readings=[
                            dict(
                                rank=k,
                                credit=ranks[k - 1][2],
                                ticket=list(ranks[k - 1][4]),
                            )
                            for k in interesting
                        ],
                    )
                arm[mode] = observations
                if seed == 1501 and mode == "ordinary":
                    end = after_source(state, words)
                    report = {}
                    one = observations["51"]["readings"]
                    assert [x["credit"] for x in one] == [1754, 1777]
                    reported_even = (one[0]["ticket"][0] == 72) == (
                        one[1]["ticket"][0] == 30
                    )
                    assert reported_even == (m in (0, 9))
                    for strategy in ("truth", "invert", "silent"):
                        report_words = book(row["runs"][str(m)]["reports"][strategy])
                        rs, _, _, issued, _, _, _ = incidence(end, report_words)
                        ts = Counter(t[0] for t in issued)
                        yes = (m in (0, 9)) != (strategy == "invert")
                        from51 = 0 if strategy == "silent" else 3 * (1 + int(yes))
                        assert ts == Counter({51: from51, 47: 6})
                        assert all(
                            1
                            + 6 * (h in (51, 47))
                            + sum(1 if (x & 7) >= 3 else -1 for x in ws)
                            >= 1
                            for h, ws in report_words.items()
                        )
                        arrivals = receipts(rs, 30)
                        first_two = [e[4][0] for e in arrivals[:2]]
                        expected = (
                            [47, 47]
                            if strategy == "silent"
                            else [51, 51 if yes else 47]
                        )
                        assert first_two == expected
                        report[strategy] = dict(
                            payers=first_two, credits=[e[2] for e in arrivals[:2]]
                        )
                    arm["reportAt30"] = report
            arms[str(m)] = arm
        if seed == 1501:
            different = row["differingSites"]
            for tag, groups in (("hand", ({0}, {1})), ("credit", ({3}, {6}))):
                for a, b in combinations(masks, 2):
                    expected = set()
                    if (a ^ b) & 1:
                        expected |= groups[0]
                    if (a ^ b) & 8:
                        expected |= groups[1]
                    assert set(different[tag][f"{a}/{b}"]) == expected
            for tag in ("stock", "page", "mask"):
                assert not any(different[tag].values())
            changed = set(different["known"]["0/1"])
            assert len(changed) == 460 and 76 in changed
            for a, b in combinations(masks, 2):
                assert set(different["known"][f"{a}/{b}"]) == (
                    changed if (a ^ b) & 1 else set()
                )
            # Distances here count available contacts, without assigning them a duration.
            distance = {15: 0, 30: 0}
            frontier = set(distance)
            depth = 0
            while frontier:
                depth += 1
                frontier = {
                    v
                    for h in frontier
                    for v in sites[h]["near"]
                    if v in sites and v not in distance
                }
                distance.update({v: depth for v in frontier})
            assert (distance[0], distance[1], min(distance[v] for v in changed)) == (
                7,
                2,
                2,
            )
        classification = {}
        for mode in ("ordinary", "serial"):
            classification[mode] = {}
            for h in (15, 30, 51):
                rows = [payer_lists[m, mode, h] for m in masks]
                codes = [tuple(x) for x in rows]
                earliest = next(
                    (
                        k
                        for k in range(1, min(map(len, rows)) + 1)
                        if set(x[:k] for x in codes[:2]).isdisjoint(
                            x[:k] for x in codes[2:]
                        )
                    ),
                    None,
                )
                classification[mode][str(h)] = dict(
                    earliestParity=earliest,
                    completeClasses=[
                        [m for m, x in zip(masks, codes) if x == code]
                        for code in dict.fromkeys(codes)
                    ],
                )
        pair = lambda m, mode: tuple(payer_lists[m, mode, 51][k - 1] for k in (21, 44))
        if seed == 1501:
            assert [pair(m, "ordinary") for m in masks] == [
                (72, 30),
                (76, 76),
                (72, 76),
                (76, 30),
            ]
            for k in (0, 1):
                values = [pair(m, "ordinary")[k] for m in masks]
                assert Counter(values[:2]) == Counter(values[2:])
        result[str(seed)] = dict(
            masks=masks,
            holdingsAboveReserve=3 * len(sponsors),
            native=arms,
            classification=classification,
            differingSiteCounts=compare_registers(
                starts, row["differingSites"], sites, masks
            ),
        )
        if seed == 1501:
            result["1501"]["allSourceSettingsAt51"] = validate_source_decoder(
                row, surveys, source, sites
            )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(read(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print(
        "Replayed all bilateral releases, register controls and shared answers at 30."
    )
