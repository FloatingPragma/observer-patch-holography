"""Read the station-72 intervention and optionally repeat the native acquisition."""

import argparse
from collections import Counter
import gzip
import hashlib
from importlib import import_module
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
TRIALS = CANDIDATE / "observer_trials"
sys.path[:0] = [str(TRIALS), str(CANDIDATE)]
tickets = import_module("tickets")

BOOKS = HERE / "turn-books.json.gz"
ISOLATED_SHA = "5e882e3a6e94d561e2bb4e451e7f9a629a2901751766cbe4f728f0e2864c2258"
MARKER = (72, 2, 581)


def packed(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def digest(value):
    return hashlib.sha256(packed(value)).hexdigest()


def pilots():
    raw = (TRIALS / "data/isolated-trials.json.gz").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ISOLATED_SHA
    archive = json.loads(gzip.decompress(raw))
    by_grant = {t["grant"]: t for t in archive["trials"]}
    return archive, by_grant


def cut_index(route):
    return next(i for i, (s, _, _) in enumerate(route) if (s[0], *s[3:]) == MARKER)


def acquire():
    import numpy as np
    from continuation import reserve, advance_reserved
    from engine import prepare, Settlement
    from reacquire import books, snapshot

    archive, by_grant = pilots()
    trial = by_grant[15]
    route = tickets.solo_flight(trial, archive["sink"])
    end = cut_index(route) + 1
    mesh = prepare(level=202, placement=1, seed=1499, stock=4, reverse_priority=True)
    cold = Settlement(mesh).advance()
    assert cold.fingerprint() == archive["root"]
    shell = [int(v) for u in (0, 2) for v in mesh.near[u]]
    live = reserve(cold, shell + [0] * 15 + [72])
    del cold
    advance_reserved(live, shell)
    for _ in range(14):
        advance_reserved(live, [0])
    assert live.settled and np.all(live.stock[mesh.active] == 1)
    launch = snapshot(live)
    advance_reserved(live, [0], limit=1)
    while live.sent[72, 2] < MARKER[2]:
        assert not live.settled
        advance_reserved(live, limit=1)
    prefix = books(live, launch)
    tickets.checked_prefix(prefix, route[:end], trial)
    assert route[end - 1][1] == 49 and live.stock[49] == 2
    assert np.count_nonzero(live.stock[mesh.active] > 1) == 1
    assert (live.credit[72], live.debit[72], live.hand[72]) == (1740, 1743, 0)
    mid = snapshot(live)
    # Replay from the untouched cut with the extra grant withheld.
    twin = reserve(live, [])
    advance_reserved(twin)
    assert twin.settled and np.all(twin.stock[mesh.active] == 1)
    tickets.checked_prefix(books(twin, launch), route, trial)
    without = books(twin, mid)
    del twin

    advance_reserved(live, [72])
    assert live.settled and np.all(live.stock[mesh.active] == 1)
    with_local = books(live, mid)
    return dict(
        root=archive["root"],
        sink=archive["sink"],
        prefix=prefix,
        withheld=without,
        localGrant=with_local,
    )


def transfer(event):
    return dict(
        payer=event["ticket"][0], side=event["ticket"][1], ordinal=event["ticket"][2]
    )


def proof(local, sources, sink):
    case = dict(local=local, grants=sources)
    ledger, _ = tickets.books(case, sink)
    issues = {
        e["ticket"]: (u, i)
        for u, words in ledger.items()
        for i, e in enumerate(words)
        if e["op"] < 3
    }
    all_keys = set()
    report = {}
    for source in sources:
        trace = tickets.follow(case, sink, source)
        assert trace["end"] == "collection"
        route = trace["route"]
        keys = [x["issue"]["ticket"] for x in route]
        assert len(set(keys)) == len(keys) and all_keys.isdisjoint(keys)
        all_keys.update(keys)
        # Read backwards independently from the terminal debit. Each local
        # predecessor must be its unique funding receipt until the opening.
        back = []
        key = keys[-1]
        while True:
            u, i = issues[key]
            back.append(key)
            assert ledger[u][i]["before"] == 1 and ledger[u][i]["after"] == 0
            if i == 0:
                assert u == source
                break
            prev = ledger[u][i - 1]
            assert prev["op"] >= 3 and prev["before"] == 0 and prev["after"] == 1
            key = prev["ticket"]
        assert list(reversed(back)) == keys
        events = []
        for leg, row in enumerate(route, 1):
            for kind in ("issue", "receipt"):
                e = row[kind]
                if e and e["site"] == 72:
                    events.append(
                        dict(
                            kind=kind,
                            leg=leg,
                            credit=e["credit"],
                            entry=e["version"],
                            peer=e["peer"],
                            **transfer(e),
                        )
                    )
        report[str(source)] = dict(
            transfers=len(keys),
            ticketDigest=digest(keys),
            terminal=transfer(route[-1]["issue"]),
            terminalCredit=route[-1]["issue"]["credit"],
            terminalEntry=route[-1]["issue"]["version"],
            station72=events,
        )
    assert all_keys == set(issues)
    return report


def analyze(record):
    archive, by_grant = pilots()
    assert (record["root"], record["sink"]) == (archive["root"], archive["sink"])
    trial = by_grant[15]
    route = tickets.solo_flight(trial, archive["sink"])
    stop = cut_index(route) + 1
    tickets.checked_prefix(record["prefix"], route[:stop], trial)
    assert route[stop - 1][0] == [72, 3483, 1740, 2, 581]
    assert route[stop - 1][2] == [49, 3624, 1811, 1, 581]
    # Compare every archived baseline suffix word and opening count with
    # its independently reconstructed location in the existing solo record.
    w = record["withheld"]
    touched = Counter()
    for issue, peer, receipt in route[stop:]:
        touched[issue[0]] += 1
        if receipt:
            touched[peer] += 1
    assert set(map(int, w)) == set(touched)
    for u, n in touched.items():
        b = w[str(u)]
        original = trial["sites"][str(u)]
        offset = b["credit"] + b["debit"] - original["version"]
        words = bytes.fromhex(original["words"])
        pre = record["prefix"].get(str(u), {}).get("words", "")
        assert offset == len(bytes.fromhex(pre)) and len(words) == offset + n
        assert bytes.fromhex(b["words"]) == words[offset:]
        assert b["credit"] == original["credit"] + sum(
            x & 7 >= 3 for x in words[:offset]
        )
        assert b["sent"] == [
            v + sum(x & 7 == s for x in words[:offset])
            for s, v in enumerate(original["issued"])
        ]
        assert (b["near"], b["priority"]) == (original["near"], original["incoming"])
    base = proof(w, [49], record["sink"])
    added = proof(record["localGrant"], [49, 72], record["sink"])
    assert base["49"]["transfers"] == 2202
    assert [added[str(u)]["transfers"] for u in (49, 72)] == [1569, 2187]
    assert not added["49"]["station72"]
    assert (
        base["49"]["terminal"]
        == added["72"]["terminal"]
        == dict(payer=6316, side=0, ordinal=38)
    )

    def incoming(seq):
        return [
            (e["payer"], e["side"], e["ordinal"], e["credit"])
            for e in seq
            if e["kind"] == "receipt"
        ]

    a = incoming(base["49"]["station72"])
    b = incoming(added["72"]["station72"])
    assert a == [(103, 1, 556, 1741), (51, 2, 581, 1742)]
    assert b == [(51, 2, 581, 1741), (103, 1, 556, 1742), (49, 0, 606, 1743)]
    isolated = {}
    for grant in (12, 15):
        t = by_grant[grant]
        solo = tickets.solo_flight(t, record["sink"])
        arrivals = []
        for i, (s, u, r) in enumerate(solo):
            if u == 72:
                next_issue, payee, _ = solo[i + 1]
                assert next_issue[:3] == [u, r[1] + 1, r[2]]
                arrivals.append(
                    dict(
                        credit=r[2],
                        entry=r[1],
                        fromPeer=s[0],
                        toPeer=payee,
                        nextSide=next_issue[3],
                    )
                )
        isolated[str(grant)] = dict(words=t["sites"]["72"]["words"], visits=arrivals)
    assert isolated["12"]["words"] == isolated["15"]["words"] == "fdfafbf8fcf9"
    return dict(
        root=record["root"],
        booksContentSHA256=digest(record),
        originalPrefixTransfers=stop,
        commonPrefixDigest=digest(record["prefix"]),
        originalAt49=route[stop - 1][2],
        localMarker=route[stop - 1][0],
        isolatedControl=isolated,
        withheld=base,
        localGrant=added,
    )


def replay(data):
    def frame(label, substrate, observer, clock, reading, numbers):
        return dict(
            label=label,
            substrate=substrate,
            observer=observer,
            clock=clock,
            reading=reading,
            values=[dict(label=k, value=str(v)) for k, v in numbers],
        )

    def terminal_ticket(trace):
        e = trace["terminal"]
        return f"{e['payer']}, side {e['side']}, ordinal {e['ordinal']}"

    base = data["withheld"]["49"]
    original = data["localGrant"]["49"]
    ref = data["localGrant"]["72"]
    return dict(
        id="turn-tally",
        title="Whose turn did station 72 count?",
        rows=["OW-03"],
        preparation="On bounded Level 202, grant 15 releases one original at 0. Fork immediately after 72’s first issue of the original to 49. Withhold or add one unit at 72.",
        scope="Tests whether a local turn tally follows the same freely travelling excitation. Both lineages are identified through collection. A material phase or frequency remains unmeasured.",
        frames=[
            frame(
                "A shared starting receipt",
                "49 has received the original from 72 on side 2, ticket 581.",
                "Stations 72 and 49",
                "72 credit 1740, entry 3483 · 49 credit 1811, entry 3624",
                "The two preparations share every payment up to this cut.",
                [("Shared transfers from release", data["originalPrefixTransfers"])],
            ),
            frame(
                "Withhold the extra grant",
                "103 pays 72 on its side 1, ticket 556. Then 51 pays 72 on side 2, ticket 581.",
                "Station 72",
                "Credits 1741, 1742 · entries 3484, 3486",
                "Both receipts fund the original. Its three visits make 72 issue on doors 2, 0, 1.",
                [("Original transfers after the cut", base["transfers"])],
            ),
            frame(
                "Launch a local reference",
                "The comparison arm admits one unit at 72 while the original is already at 49. Station 72 pays 51 on door 0, ticket 582.",
                "Station 72",
                "Credit 1740 · entry 3484",
                "The new unit turns the hand once without advancing the receipt clock.",
                [("Local grants at the cut", 1)],
            ),
            frame(
                "Read the same two tickets",
                "The same tickets from 51 and 103 now arrive in reversed order, from 51 first.",
                "Station 72",
                "Credits 1741, 1742 · entries 3485, 3487",
                "Both arrivals are the local reference. At 1743 the reference returns once more, this time from 49.",
                [("Original returns after the cut", 0), ("Reference returns", 3)],
            ),
            frame(
                "Trace the terminal debits backwards",
                "Both separately funded trajectories reach their collector debit. Each intervening working payment has one possible funding receipt or opening unit.",
                f"Issuers {original['terminal']['payer']} and {ref['terminal']['payer']}",
                f"Original credit {original['terminalCredit']}, entry {original['terminalEntry']} · reference credit {ref['terminalCredit']}, entry {ref['terminalEntry']}",
                "Reading the tickets backwards recovers 49 for the original and 72 for the reference. The local turn counted at 72 cannot identify a material cycle.",
                [
                    ("Original transfers", original["transfers"]),
                    ("Reference transfers", ref["transfers"]),
                    ("Original terminal ticket", terminal_ticket(original)),
                    ("Reference terminal ticket", terminal_ticket(ref)),
                ],
            ),
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument(
        "--reacquire",
        action="store_true",
        help="repeat both native arms from the cold settlement",
    )
    actions.add_argument(
        "--record", action="store_true", help="repeat and write the experiment"
    )
    args = parser.parse_args()
    if args.record:
        record = acquire()
        BOOKS.write_bytes(gzip.compress(packed(record), mtime=0))
    else:
        record = json.loads(gzip.decompress(BOOKS.read_bytes()))
        if args.reacquire:
            assert acquire() == record
    evidence = analyze(record)
    for name, value in [
        ("turn-readings.json", evidence),
        ("turn-replay.json", replay(evidence)),
    ]:
        output = json.dumps(value, indent=2, ensure_ascii=False) + "\n"
        if args.record:
            (HERE / name).write_text(output, encoding="utf-8")
        else:
            assert (HERE / name).read_text(encoding="utf-8") == output, name
    print(
        "72’s two return tickets switch lineage; both reverse traces cover all 3,756 funded-arm issues."
    )


if __name__ == "__main__":
    main()
