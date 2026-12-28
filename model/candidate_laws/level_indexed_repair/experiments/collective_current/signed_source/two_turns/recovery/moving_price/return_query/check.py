"""Read the paid paths, the controlled intervention, and positive entries at the catcher."""

import argparse
from collections import Counter
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
previous = runpy.run_path(str(HERE.parent / "check.py"))
read_books = previous["read_books"]
paid_path = previous["paid_path"]
meter = runpy.run_path(str(HERE.parents[2] / "read.py"))["meter"]
U, V = 33358346, 33358363
SOURCES = previous["SOURCES"]


def catcher_events(words, cup, roster):
    version = credit = 1  # the identical captured receipt
    acts = []
    for n, raw in enumerate(words, 1):
        for w in bytes.fromhex(raw):
            assert 0 <= w < 6
            version += 1
            incoming = w >= 3
            credit += int(incoming)
            other = roster[str(cup)][int(incoming)][w - 3 if incoming else w]
            acts.append(
                dict(
                    entry=version,
                    credit=credit,
                    grant=n,
                    act="receipt" if incoming else "issue",
                    peer=other,
                )
            )
    return acts


def first_disagreement(a, b):
    for n, (x, y) in enumerate(zip(a, b), 1):
        if x != y:
            return n
    return None


def account(stages, funding, roster):
    balance = Counter(funding)
    sends = Counter()
    directed = Counter()
    for block in stages:
        _, tickets = read_books(block, roster)
        directed.update(tickets)
        for (u, v, t), n in tickets.items():
            assert t == 0
            balance[u] -= n
            balance[v] += n
            sends[u] += n
    return balance, sends, directed


def verify():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    older = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert {(s["priority"], s["branch"]) for s in d["settings"]} == set(
        product(range(2), repeat=2)
    )
    comparisons = []
    count = 0
    for s in d["settings"]:
        p, b, cup = s["priority"], s["branch"], s["catcher"]
        prior = next(
            z for z in older["settings"] if (z["priority"], z["second"]) == (p, b)
        )
        assert s["setup"] == prior["setup"] and cup == prior["catcher"]
        roster = d["rosters"][p]
        weights, offsets = meter(roster, d["support"], d["reporters"])
        assert U not in offsets and V not in offsets and len(offsets) == 85

        def reading(probe):
            local, _ = read_books(probe, roster)
            return (
                sum(
                    table[
                        roster[str(u)][0].index(
                            next(v for kind, v, _ in local[u] if kind == "out")
                        )
                    ]
                    for u, table in offsets.items()
                )
                % 3
            )

        blanks = {mode: reading(z) for mode, z in s["standards"].items()}
        assert blanks["flight"] == blanks["split"]
        runs, unturned, paths, first_control, signed = {}, {}, {}, {}, {}
        for row in s["rows"]:
            src = row["source"]
            (full,) = row["flight"]
            early, late = row["split"]
            # No paid stage uses 33358346's initial hand after its independent intake.
            assert (
                row["unturned"] == row["split"]
                and early == s["onlySuffix"]
                and row["reversed"] == [late, early]
            )
            path = paid_path(full, src, roster)
            prefix = paid_path(late, src, roster)
            suffix = paid_path(early, V, roster)
            assert path == prefix + suffix and prefix[-1] == U and suffix[-1] == cup
            old = next(v for v in prior["flights"] if v["source"] == src)
            assert path == [src, *[e["payee"] for e in old["flight"]]]
            assert not (set(prefix) & set(suffix))
            assert str(V) not in s["setup"] and str(V) not in late
            actual, _ = read_books(full, roster)
            independent, _ = read_books(early, roster)
            assert actual[V] == [("in", U, 0), ("out", 33358366, 0)] and independent[
                V
            ] == [("out", 33358366, 0)]
            for mode, steps, funds in (
                ("flight", [full], [src]),
                ("split", [early, late], [V, src]),
            ):
                delta, _, _ = account(
                    [s["setup"], *steps],
                    [*funds, 33358338, 33363999 if b else 33363992, 32677318, 33360928],
                    roster,
                )
                assert all(delta[u] == 0 for u in offsets)
                value = (reading(row[mode + "Meter"]) - blanks[mode]) % 3
                assert value == weights.get(src, 0) == SOURCES.index(src)
                assert signed.setdefault(src, value) == value
            assert str(cup) not in late and early[str(cup)] == full[str(cup)]
            assert len(path) == 22 and len(suffix) == 9 and len(prefix) == 13
            bal, hand, tickets = account([full], [src], roster)
            broken, dials, part = account([early, late], [V, src], roster)
            assert tickets == part + Counter({(U, V, 0): 1})
            broken[U] -= 1  # one fewer opening unit
            dials[U] += 1  # one additional opening door advance
            assert bal == broken and hand == dials
            query = row["query"]
            assert query == row["splitQuery"]
            assert len(query) == len(row["unturnedQuery"]) == 96
            walks = [paid_path(step, cup, roster) for step in query]
            assert all(len(w) >= 2 for w in walks)
            assert (
                walks[0][1]
                == old["readings"][str(cup)]["arrival"]["events"][1]["payee"]
            )
            assert old["readings"][str(cup)]["arrival"]["events"][0]["refused"] == [
                1,
                1,
            ]
            runs[src] = [step[str(cup)] for step in query]
            paths[src] = walks
            unturned[src] = row["unturnedQuery"]
            first_control[src] = first_disagreement(runs[src], unturned[src])
            count += len(walks)
        assert set(runs) == set(SOURCES)
        assert [first_control[s] for s in SOURCES] == (
            [89, 89, 87] if b == 0 else [45, 45, 45]
        )
        diffs = []
        for a, c in combinations(SOURCES, 2):
            first = first_disagreement(runs[a], runs[c])
            a_events = catcher_events(runs[a], cup, roster)
            c_events = catcher_events(runs[c], cup, roster)
            # Ignore grants entirely in this second comparison.
            event = first_disagreement(
                [(x["act"], x["peer"]) for x in a_events],
                [(x["act"], x["peer"]) for x in c_events],
            )
            pair = [] if event is None else [a_events[event - 1], c_events[event - 1]]
            first_walk = first_disagreement(paths[a], paths[c])
            assert first_walk == (11 if b == 0 else 14)
            assert (
                first == (43 if b == 0 else 64)
                if c == SOURCES[1]
                else first == (15 if b == 0 else 21)
            )
            assert pair[0]["act"] == "issue" and pair[1]["act"] == "receipt"
            assert (
                pair[0]["entry"]
                == pair[1]["entry"]
                == (
                    (159 if c == SOURCES[1] else 53)
                    if b == 0
                    else (236 if c == SOURCES[1] else 69)
                )
            )
            al, cl = paths[a][first_walk - 1], paths[c][first_walk - 1]
            turn = next(i for i, (x, y) in enumerate(zip(al, cl)) if x != y)
            assert al[turn - 1] == cl[turn - 1]
            at = al[turn - 1]
            if c == SOURCES[1]:
                assert (at, al[turn], cl[turn]) == (32670748, 32670751, 32670725)
            elif b == 0:
                assert (at, al[turn], cl[turn]) == (33358336, 32670721, 33363969)
            else:
                assert (at, al[turn], cl[turn]) == (32670725, 32670748, 32670726)
            diffs.append(
                dict(
                    sources=[a, c],
                    differentGrant=first,
                    differentWalkGrant=first_walk,
                    firstDifferentTurn=dict(payer=at, recipients=[al[turn], cl[turn]]),
                    positiveEntries=pair,
                )
            )
        blank = s["onlySuffixQuery"]
        assert len(blank) == 96 and all(z[0] == blank[0] for z in runs.values())
        e1, e2 = (53, 159) if b == 0 else (69, 236)

        def key(words):
            events = catcher_events(words, cup, roster)
            return [
                (e["act"], e["peer"], e["credit"])
                for e in (events[e1 - 2], events[e2 - 2])
            ]

        blank_key = key(blank)
        assert len({tuple(key(runs[src])) for src in SOURCES}) == 3
        blank_labels = [src for src in SOURCES if key(runs[src]) == blank_key]
        blank_blocks = [first_disagreement(blank, runs[src]) for src in SOURCES]
        assert blank_labels == [SOURCES[0]] and blank_blocks == (
            [None, 43, 15] if b == 0 else [None, 64, 21]
        )
        comparisons.append(
            dict(
                priority=p,
                branch=b,
                catcher=cup,
                sourceMeterModuloThree=signed,
                unturnedFirstDifferentGrant=first_control,
                noDonor=dict(
                    twoEntries=blank_key,
                    matchedSources=blank_labels,
                    firstDifferentGrants=blank_blocks,
                ),
                pairs=diffs,
            )
        )
    return dict(
        verifiedFlights=12,
        interruptedFlights=12,
        matchedFullQueryStages=count,
        pairs=comparisons,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    r = verify()
    raw = json.dumps(r, indent=2) + "\n"
    f = HERE / "readings.json"
    if args.record:
        f.write_text(raw)
    assert raw == f.read_text()
    print("Verified", r["matchedFullQueryStages"], "postcapture grant stages.")
