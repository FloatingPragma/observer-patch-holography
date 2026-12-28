"""Recover the three physical task prices from successful and refused native requests."""

import argparse
from collections import Counter, deque
from copy import deepcopy
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read_books = runpy.run_path(str(HERE.parents[1] / "read.py"))["read_books"]
SITES = (33358346, 33358363)
SOURCES = (32670748, 32676866, 33358336)
TASKS = (33363992, 33363994)


def snapshot(data, roster):
    local, sends = read_books(data, roster)
    version = Counter({u: len(events) for u, events in local.items()})
    credit = Counter(
        {u: sum(k == "in" for k, _, _ in events) for u, events in local.items()}
    )
    used = Counter({(u, v): n for (u, v, t), n in sends.items() if t == 0})
    return version, credit, used


def stamp(book, u):
    return [book[0][u], book[1][u]]


def payment(record, book, roster):
    version, credit, used = book
    u, k, o = record["ticket"]
    v = roster[str(u)][0][k]
    assert v == record["payee"] and used[u, v] + 1 == o
    used[u, v] += 1
    version[u] += 1
    version[v] += 1
    credit[v] += 1
    assert stamp(book, u) == record["issue"] and stamp(book, v) == record["intake"]
    if "words" in record:
        assert record["words"] == [k, 3 + roster[str(v)][1].index(u)]


def price(assay, u, opening, roster):
    assert assay["start"] == stamp(opening, u)
    bank = deepcopy(opening)
    grants = 0
    prices = []
    for event in assay["events"]:
        if "refused" in event:
            assert event["refused"] == stamp(bank, u)
            grants += 1
        else:
            assert event["ticket"][0] == u
            payment(event, bank, roster)
            prices.append((event["payee"], grants))
    assert len(prices) == 3 and {v for v, _ in prices} == set(roster[str(u)][0])
    return prices


def paid_path(block, source, roster):
    local, totals = read_books(block, roster)
    todo = {
        u: deque(v for k, v, _ in events if k == "out") for u, events in local.items()
    }
    u = source
    path = [u]
    while todo.get(u):
        v = todo[u].popleft()
        path.append(v)
        u = v
    assert len(path) == 1 + sum(totals.values())
    return path


def future(blocks, catcher, roster):
    prices = {}
    paths = []
    for n, block in enumerate(blocks, 1):
        path = paid_path(block, catcher, roster)
        for u, v in zip(path, path[1:]):
            if u == catcher:
                prices.setdefault(v, n)
        paths.append(path)
    assert set(prices) == set(roster[str(catcher)][0])
    return list(prices.items()), paths


def verify():
    a = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = json.loads(
        gzip.decompress((HERE.parents[1] / "side_contact/books.json.gz").read_bytes())
    )
    assert {(r["priority"], r["second"]) for r in a["settings"]} == set(
        product(range(2), repeat=2)
    )
    results = []
    count = 0
    flight_count = 0
    delayed_trials = 0
    suffix_count = 0
    for setting in a["settings"]:
        p = setting["priority"]
        b = setting["second"]
        roster = a["rosters"][p]
        cup = setting["catcher"]
        base = snapshot(setting["setup"], roster)
        dark = {
            u: price(setting["dark"][str(u)], u, base, roster) for u in (*SITES, cup)
        }
        direct = {
            u: price(setting["direct"][str(u)], u, base, roster) for u in (*SITES, cup)
        }
        for u in dark:
            assert [v for v, _ in dark[u]] == [v for v, _ in direct[u]]
            assert [n for _, n in dark[u]] == ([2, 3, 4] if u == cup else [1, 2, 3])
            assert [n for _, n in direct[u]] == [n - 1 for _, n in dark[u]]
        free_blank, _ = future(setting["darkFree"], cup, roster)
        free_direct, dpath = future(setting["directFree"], cup, roster)
        free_short, spath = future(setting["shortFree"], cup, roster)
        _, short = read_books(setting["shortFlight"], roster)
        assert short == {(TASKS[b], cup, 0): 1}
        assert [n for _, n in free_blank] == [2, 3, 3]
        assert [n for _, n in free_direct] == [1, 2, 2]
        assert free_short == free_direct
        assert dpath[1][:3] == [cup, TASKS[b], cup] and spath[1][:3] == [
            cup,
            TASKS[b],
            33363999,
        ]
        first_return = spath[1][1:].index(cup) + 1
        assert first_return == (6 if b == 0 else 8)
        assert {r["source"] for r in setting["flights"]} == set(SOURCES)
        for row in setting["flights"]:
            flight_count += 1
            tickets = row["flight"]
            sourcebooks = next(
                r["science"][0]
                for r in original["exposures"]
                if (
                    r["mode"],
                    r["source"],
                    r["priority"],
                    r["contact"],
                    r["right"],
                    r["bystanders"],
                )
                == ("science", row["source"], p, 1, b, [0, 0])
            )
            assert [row["source"], *[e["payee"] for e in tickets]] == paid_path(
                sourcebooks, row["source"], original["rosters"][p]
            )
            assert (
                len(tickets) == 21
                and tickets[0]["ticket"][0] == row["source"]
                and tickets[-1]["payee"] == cup
            )
            book = deepcopy(base)
            cuts = []
            for j, e in enumerate(tickets):
                if j:
                    assert e["ticket"][0] == tickets[j - 1]["payee"]
                payment(e, book, roster)
                cuts.append(deepcopy(book))
            extracted = {}
            for u in (*SITES, cup):
                reads = row["readings"][str(u)]
                at = next(i for i, e in enumerate(tickets) if e["payee"] == u)
                endpoints = dict(upstream=at - 1, arrival=at)
                if u != cup:
                    endpoints.update(forwarded=at + 1, collected=20)
                summary = {}
                for name, i in endpoints.items():
                    assay = reads[name]
                    assert assay["after"] == tickets[i]
                    s = price(assay, u, cuts[i], roster)
                    count += 3
                    if name == "upstream":
                        assert s == dark[u]
                    elif name == "arrival":
                        assert s == direct[u]
                    else:
                        peers = [v for v, _ in dark[u]]
                        assert s == list(zip(peers[1:] + peers[:1], [1, 2, 3]))
                    summary[name] = s
                if u == cup:
                    book = deepcopy(cuts[-1])
                    driver = setting["driver"]
                    for event in row["delay"]:
                        if "refused" in event:
                            assert event["refused"] == stamp(book, driver)
                        else:
                            assert event["ticket"][0] in (driver, cup)
                            payment(event, book, roster)
                    moves = [event for event in row["delay"] if "ticket" in event]
                    assert [e["payee"] for e in moves if e["ticket"][0] == cup] == [
                        v for v, _ in summary["arrival"]
                    ]
                    assert [e["intake"] for e in moves if e["payee"] == cup] == [
                        [2, 2],
                        [4, 3],
                        [6, 4],
                    ]
                    assert stamp(cuts[-1], u) == [1, 1] and stamp(book, u) == [7, 4]
                    assert (
                        price(reads["threeTicks"], u, book, roster)
                        == summary["arrival"]
                    )
                    count += 3
                    delayed_trials += 1
                extracted[str(u)] = summary
            cost, fpath = future(row["freePrice"], cup, roster)
            assert (
                [n for _, n in cost] == [1, 2, 3]
                and fpath[1][:3] == spath[1][:3]
                and cup not in fpath[1][1:]
            )
            if row["source"] == SOURCES[0]:
                path = [row["source"], *[e["payee"] for e in tickets]]
                suffix_prices = {}
                for i, suffix in enumerate(setting["suffixes"]):
                    assert suffix["source"] == path[i]
                    assert (
                        paid_path(suffix["flight"], suffix["source"], roster)
                        == path[i:]
                    )
                    amounts, _ = future(suffix["freePrice"], cup, roster)
                    assert [v for v, _ in amounts] == [v for v, _ in cost]
                    suffix_prices[21 - i] = amounts[-1][1]
                assert path[-3] == 33363999 and suffix_prices == {
                    k: 2 if k == 1 else 3 for k in range(1, 22)
                }
                suffix_count += len(suffix_prices)
            if row["source"] == SOURCES[0] and p == 0:
                results.append(
                    dict(
                        second=b,
                        catcher=cup,
                        prices=extracted,
                        freeBlank=free_blank,
                        freeDirect=free_direct,
                        freeFlight=cost,
                        secondGrantDirectPath=dpath[1],
                        secondGrantShortPath=spath[1],
                        secondGrantFlightPath=fpath[1],
                        suffixThirdPrices=suffix_prices,
                        atTransfers=[e for e in tickets if e["payee"] in (*SITES, cup)],
                    )
                )
    assert (count, flight_count, delayed_trials, suffix_count) == (396, 12, 12, 84)
    return dict(
        flights=flight_count,
        isolatedDoorPrices=count,
        threeTickControls=delayed_trials,
        commonSettings=len(a["settings"]),
        matchedSuffixControls=suffix_count,
        registeredThirdGrantForecasts=[
            dict(paidHops=1, predicted=3, observed=2),
            dict(paidHops=2, predicted=3, observed=3),
        ],
        examples=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    r = verify()
    raw = json.dumps(r, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(r["flights"], "flights;", r["isolatedDoorPrices"], "witnessed task prices")
