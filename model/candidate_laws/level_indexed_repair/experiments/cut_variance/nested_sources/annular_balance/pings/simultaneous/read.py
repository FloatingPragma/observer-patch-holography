"""Compare local receipt intervals of price-matched native bilateral exchanges."""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(words, sites, origins, sink):
    """Match directed ticket *and* payload at both endpoints with their own dates."""
    issued, received = {}, {}
    events, doors = defaultdict(list), defaultdict(list)
    for text, word in words.items():
        site = int(text)
        clock, page, start = origins[site]
        outgoing, incoming = start.copy(), Counter()
        for b in bytes.fromhex(word):
            port = b & 7
            payload = b >> 3
            page += 1
            assert payload == 31 and port < 6
            if port < 3:
                neighbour = sites[site]["near"][port]
                outgoing[port] += 1
                ticket = (site, port, outgoing[port])
                doors[site, neighbour].append((page, ticket))
                issued[ticket] = (neighbour, clock, page, payload)
            else:
                neighbour = sites[site]["priority"][port - 3]
                slot = sites[neighbour]["near"].index(site)
                incoming[neighbour] += 1
                ticket = (
                    neighbour,
                    slot,
                    origins[neighbour][2][slot] + incoming[neighbour],
                )
                clock += 1
                received[ticket] = (site, clock, page, payload)
            events[site].append((ticket, port < 3, clock, page, payload))
    assert {t for t, x in issued.items() if x[0] != sink} == set(received)
    for ticket, (receiver, _, _, tag) in received.items():
        assert issued[ticket][0] == receiver and issued[ticket][3] == tag
    return issued, received, doors, events


def reciprocal(annulus, decoded):
    issued, received, doors, _ = decoded
    measured = {}
    for request, (peer, sent, sent_page, _) in issued.items():
        caller = request[0]
        if caller not in annulus or request not in received:
            continue
        _, arrived, arrival_page, _ = received[request]
        train = doors[peer, caller]
        start = bisect_right(train, (arrival_page, (float("inf"),)))
        for index in range(start, len(train)):
            answer = train[index][1]
            _, answered, answer_page, _ = issued[answer]
            _, ended, end_page, _ = received[answer]
            assert end_page > sent_page and answer_page > arrival_page
            measured[request, answer] = (
                (sent, arrived, answered, ended),
                index == start,
                answer_page == arrival_page + 1,
            )
    return measured


def check(pings, native):
    cut = pings.parents[2]
    previous = load(cut / "books-202-1500.json.gz")
    sites = {int(h): row for h, row in previous["sites"].items()}
    singles = load(pings / "books.json.gz")
    annulus = set(singles["annulus"])
    assert len(annulus) == 35
    begin = run_path(str(pings / "read.py"))["origins"]
    origins = {
        m: begin(sites, previous["modes"]["location"]["runs"][m]["words"])
        for m in ("2", "3")
    }
    for mask in origins:
        assert native[f"{mask}/blank"] == {}
        for h in (1, 2, 6, 34, 36, 59):
            assert native[f"{mask}/{h}"] == singles["arms"][mask][str(h)]
    counts, intervals = Counter(), Counter()
    example = {}
    for x, y in combinations(sorted(annulus), 2):
        label = f"{x},{y}"
        words = {m: native[f"{m}/{label}"] for m in origins}
        counts["completeCases"] += 1
        counts["allFreshBooksIdentical"] += words["2"] == words["3"]
        both = {
            m: decode(w, sites, origins[m], previous["sink"]) for m, w in words.items()
        }
        local_change = False
        extra_receipts = set()
        for h in annulus:
            a, b = (both[m][3][h] for m in ("2", "3"))
            shared = min(len(a), len(b))
            # Exact prefix includes ticket identities, send/receive, payload, local credit and page.
            assert a[:shared] == b[:shared]
            counts["matchedLocalEvents"] += shared
            if a != b:
                local_change = True
                counts["strictAnnularPrefixes"] += 1
                for arm, events in (("2", a), ("3", b)):
                    if any(not event[1] for event in events[shared:]):
                        extra_receipts.add(arm)
            if label == "1,34" and h == 1:
                example = {m: both[m][3][h] for m in both}
        counts["casesWithAnnularChange"] += local_change
        if extra_receipts:
            counts["caseWithExtraReceipt" + "".join(sorted(extra_receipts))] += 1
        a, b = (reciprocal(annulus, both[m]) for m in ("2", "3"))
        for key in a.keys() & b.keys():
            dates, first, immediate = a[key]
            dates2, first2, immediate2 = b[key]
            assert dates == dates2 and immediate == immediate2
            sent, _, _, end = dates
            counts["allLaterMatched"] += 1
            intervals[end - sent] += 1
            counts["matchedFirstReturn"] += first and first2
            counts["immediateOnBoth"] += immediate
        counts["allLaterOnlyMask2"] += len(a.keys() - b.keys())
        counts["allLaterOnlyMask3"] += len(b.keys() - a.keys())
    assert (
        counts["completeCases"],
        counts["allFreshBooksIdentical"],
        counts["strictAnnularPrefixes"],
    ) == (595, 529, 577)
    assert (
        counts["allLaterMatched"],
        counts["matchedFirstReturn"],
        counts["immediateOnBoth"],
    ) == (9685, 8928, 3514)
    sensitivity = {}
    for mask, origin in origins.items():
        for h, donations, pair, expected, immediate in (
            (
                57,
                "36,57",
                ((57, 1, 640), (34, 1, 641)),
                [(1914, 1919, 1919, 1915), (1914, 1919, 1919, 1916)],
                True,
            ),
            (
                2,
                "2,11",
                ((11, 0, 649), (22, 1, 650)),
                [(1943, 1943, 1945, 1944), (1942, 1943, 1945, 1945)],
                False,
            ),
        ):
            frames = (singles["arms"][mask][str(h)], native[f"{mask}/{donations}"])
            for word, dates, key in zip(
                frames, expected, (str(h), donations), strict=True
            ):
                record = decode(word, sites, origin, previous["sink"])
                assert reciprocal(annulus, record)[pair] == (dates, True, immediate)
                caller = pair[0][0]
                local = [
                    e
                    for e in record[3][caller]
                    if record[0][pair[0]][2] <= e[3] <= record[1][pair[1]][2]
                ]
                if h == 57:
                    assert [e[0] for e in local] == (
                        [pair[0], (36, 2, 640), pair[1]]
                        if key == donations
                        else list(pair)
                    )
                sensitivity[f"{mask}/{key}"] = dict(
                    dates=dates, tickets=pair, callerWindow=local
                )
    return dict(
        counts=counts,
        callerIntervals=intervals,
        caller1AfterGrants1And34=example,
        sensitivity=sensitivity,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--pings", type=Path, default=HERE.parent)
    p.add_argument("--record", action="store_true")
    arg = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    exact = (
        json.dumps(
            check(arg.pings.resolve(), load(HERE / "simultaneous.json.gz")),
            sort_keys=True,
            indent=2,
        )
        + "\n"
    )
    saved = HERE / "readings.json"
    if arg.record:
        saved.write_text(exact)
    assert exact == saved.read_text()
    print(
        "Verified local ticket dates and every direct reciprocal comparison on 595 simultaneous releases."
    )
