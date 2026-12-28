"""Test direct and exchanged endpoint holdings under a delayed native grant."""

import argparse
from collections import Counter
from functools import cache
from itertools import product
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--write", action="store_true")
cli.add_argument(
    "--candidate",
    type=Path,
    default=HERE.parents[1],
    help="Path to the v0.1 candidate when running outside the experiment directory.",
)
args = cli.parse_args() if __name__ == "__main__" else cli.parse_args([])
LAW = args.candidate.resolve()
sys.path[:0] = [str(LAW), str(LAW / "observer_trials")]
from continuation import advance_reserved, reserve
from engine import Settlement, prepare
from tickets import books, follow

HOMES = (0, 8)
BUNDLE = LAW / "experiments/exchanged_pair/witnesses.json.gz"
END = "collection"


def sha(value):
    return sha256(
        json.dumps(value, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def counts(bank):
    return bank.credit + bank.debit


def take(parent, first, rank):
    """Acquire ordinary service, using only the second home to decide funding."""
    late = next(u for u in HOMES if u != first)
    run = reserve(parent, HOMES)
    advance_reserved(run, [first] if rank else HOMES, limit=0)
    trigger = None
    seen = 0
    target_pending = False
    prefix = counts(parent)
    reports = {}
    pauses = set()
    while not run.settled:
        old = counts(run)
        known = run.known.copy()
        advance_reserved(run, limit=1)
        new = counts(run)
        for u in HOMES:
            for index in range(old[u], new[u]):
                op = int(run.words(u)[index]) & 7
                payer = int(run.priority[u, op - 3]) if op >= 3 else u
                reports[u, index + 1] = known[payer].tolist()
        if rank and trigger is None:
            # Until opening there is one and only one spendable unit.
            for index in range(old[late], new[late]):
                op = int(run.words(late)[index]) & 7
                if op >= 3:
                    assert not target_pending
                    seen += 1
                    target_pending = True
                else:
                    assert target_pending
                    target_pending = False
                    if seen == rank:
                        assert index + 1 == new[late] and run.stock[late] == 1
                        trigger = dict(
                            site=late,
                            entry=int(index + 1),
                            credit=int(run.credit[late]),
                            nextPeer=int(run.near[late, op]),
                            side=op,
                            ordinal=int(run.sent[late, op]),
                        )
                        advance_reserved(run, [late], limit=0)
        if not run.remaining and all(run.stock[u] == 2 for u in HOMES):
            pauses.add(tuple(int(new[u]) for u in HOMES))
    assert not run.remaining and (not rank or trigger is not None)
    local = {
        str(u): dict(
            credit=int(parent.credit[u]),
            debit=int(parent.debit[u]),
            sent=parent.sent[u].tolist(),
            near=parent.near[u].tolist(),
            priority=parent.priority[u].tolist(),
            words=run.words(u)[prefix[u] :].tobytes().hex(),
        )
        for u in np.flatnonzero(parent.a.active).tolist()
    }
    return run, local, reports, pauses, trigger


def lineage(ledger, received, source, start, sink, deposits):
    """Continue only an unambiguous unit. Local grant indices precede their event."""
    u, index = source, start
    path = []
    while True:
        event = ledger[u][index]
        if event["op"] >= 3:
            return path, "another receipt before forwarding"
        if event["before"] != 1:
            return path, "more than one available unit"
        key = event["ticket"]
        if key not in received:
            assert event["peer"] == sink
            return path, END
        v, j, _ = received[key]
        receipt = ledger[v][j]
        if receipt["after"] != 1:
            return path, "receipt into occupied holding"
        path.append(receipt)
        u, index = v, j + 1
        if (u, index) in deposits:
            return path, "grant before onward payment"


def detect(parent, run, local, reports, pauses, trigger):
    case = dict(grants=list(HOMES), local=local)
    # This common parser matches every ticket with both endpoints. It initially
    # counts the delayed unit at opening. Subtract it from all earlier entries,
    # then compare every corrected local balance with the archived grant record.
    ledger, incoming = books(case, parent.a.sink)
    start = {u: 0 for u in HOMES}
    if trigger:
        u = trigger["site"]
        start[u] = trigger["entry"] - int(counts(parent)[u])
        for event in ledger[u][: start[u]]:
            event["before"] -= 1
            event["after"] -= 1
        assert ledger[u][start[u] - 1]["ticket"] == (
            u,
            trigger["side"],
            trigger["ordinal"],
        )
    deposits = set(start.items())
    for u, events in ledger.items():
        balance = 0
        for index, event in enumerate(events):
            version = event["version"] - 1
            grant = sum(run.funding_log.get((u, version), ()))
            assert grant == int((u, index) in deposits)
            assert balance + grant == event["before"]
            balance = event["before"] + (1 if event["op"] >= 3 else -1)
            assert balance == event["after"] and balance >= 0
        assert balance == 0
    paths = {}
    finishes = {}
    for u in HOMES:
        paths[u], finishes[u] = lineage(
            ledger, incoming, u, start[u], parent.a.sink, deposits
        )
    by_receipt = {
        (e["site"], e["version"]): (source, leg, e)
        for source, path in paths.items()
        for leg, e in enumerate(path, 1)
    }
    assert len(by_receipt) == sum(map(len, paths.values()))

    @cache
    def reading(source, leg, u, v):
        e = by_receipt[u, v][2]
        word = int(run.words(u)[v - 1])
        return dict(
            station=u,
            origin=source,
            legs=leg,
            entry=v,
            credit=e["credit"],
            ticket=list(e["ticket"]),
            word=word,
            peer=e["peer"],
            clockReports=reports[u, v],
            compactPrefix=sha(run.words(u)[:v].tolist()),
            publicJournal=sha(list(run.journal(u))[: v + 1]),
        )

    @cache
    def past(u, version):
        prefix = {}
        stack = [(u, version)]
        while stack:
            site, end = stack.pop()
            start = prefix.get(site, int(counts(parent)[site]))
            if start >= end:
                continue
            prefix[site] = end
            base = int(counts(parent)[site])
            for event in ledger[site][start - base : end - base]:
                if event["op"] >= 3:
                    stack.append(issues[event["ticket"]])
        return prefix

    issues = {
        e["ticket"]: (u, e["version"])
        for u, log in ledger.items()
        for e in log
        if e["op"] < 3
    }
    receipts = {u: [] for u in HOMES}
    for (site, version), (source, leg, _) in by_receipt.items():
        if site in receipts:
            receipts[site].append(reading(source, leg, site, version))
    found = {"direct": [], "exchange": []}
    compatible = {"direct": [], "exchange": []}
    for left, right in product(receipts[0], receipts[8]):
        origins = (left["origin"], right["origin"])
        if len(set(origins)) != 2:
            continue
        label = "direct" if origins == HOMES else "exchange"
        ends = (left["entry"], right["entry"])
        crosses = (
            past(0, ends[0]).get(8, 0) > ends[1] or past(8, ends[1]).get(0, 0) > ends[0]
        )
        if ends in pauses:
            assert not crosses
            found[label].append([left, right])
        if not crosses:
            compatible[label].append([left["entry"], right["entry"]])
    witness = None
    endpoints = (205, 189)
    matched = [k for k, pairs in compatible.items() if list(endpoints) in pairs]
    if matched:
        (kind,) = matched
        individually = [past(u, stop) for u, stop in zip(HOMES, endpoints)]
        cut = {
            u: max(d.get(u, 0) for d in individually)
            for u in sorted(set().union(*individually))
        }
        cuts = {u: end - int(counts(parent)[u]) for u, end in cut.items()}
        assert all(cut[u] == end for u, end in zip(HOMES, endpoints))
        assert all(
            ledger[u][n - 1]["after"] == int(u in HOMES) for u, n in cuts.items()
        )
        backward = {}
        for station in HOMES:
            origin = (
                station
                if kind == "direct"
                else next(home for home in HOMES if home != station)
            )
            u, index = station, cuts[station] - 1
            signed = []
            while True:
                assert index < cuts[u]
                rec = ledger[u][index]
                assert rec["op"] >= 3 and rec["after"] == 1
                payer, version = issues[rec["ticket"]]
                j = version - int(counts(parent)[payer]) - 1
                assert 0 <= j < cuts[payer]
                debit = ledger[payer][j]
                assert debit["before"] == 1 and debit["after"] == 0
                assert debit["ticket"] == rec["ticket"]
                signed.append(
                    dict(
                        ticket=list(rec["ticket"]),
                        issueEntry=version,
                        receiver=u,
                        receiptEntry=rec["version"],
                        credit=rec["credit"],
                    )
                )
                if (payer, j) in deposits:
                    assert payer == origin
                    break
                assert j
                u, index = payer, j - 1
            item = by_receipt[station, cut[station]]
            assert len(signed) == item[1] and item[0] == origin
            backward[station] = signed[::-1]
        prefix = {}
        for u, n in cuts.items():
            record = local[str(u)]
            prefix[u] = dict(record, words=record["words"][: 2 * n])
        witness = dict(
            kind=kind,
            ordinaryPause=endpoints in pauses,
            backwardsRoutes=backward,
            cut=prefix,
            admissions={str(u): int(counts(parent)[u]) + i for u, i in deposits},
            endpointPayments={
                u: [
                    dict(
                        entry=e["version"],
                        credit=e["credit"],
                        ticket=list(e["ticket"]),
                        direction="received" if e["op"] >= 3 else "issued",
                        carried=reports[u, e["version"]],
                    )
                    for e in ledger[u][: cuts[u]]
                ]
                for u in HOMES
            },
            firstNewEntryAt8=next(
                row
                for row in run.journal(8)
                if row["version"] == int(counts(parent)[8]) + 1
            ),
        )
    return dict(
        trigger=trigger,
        outcome=found,
        compatibleReceiptEntries=compatible,
        identifiedWorkingLegs={u: len(p) for u, p in paths.items()},
        ends=finishes,
        identifiedEndpointReceipts=receipts,
        wordsDigest=sha(local),
        targetWitness=witness,
    )


def main():
    frozen = next(
        r for r in json.loads(gzip.decompress(BUNDLE.read_bytes())) if r["seed"] == 1777
    )
    parent = Settlement(prepare(level=0, seed=1777, placement=1, stock=4)).advance()
    arms = []
    for first in HOMES:
        late = next(u for u in HOMES if u != first)
        control = next(
            x["single"] for x in frozen["singleControls"] if x["source"] == first
        )
        route = follow(control, parent.a.sink, first)
        assert route["end"] == END
        visits = sum(
            leg["receipt"] is not None and leg["receipt"]["site"] == late
            for leg in route["route"]
        )
        for rank in range(0 if first == HOMES[0] else 1, visits + 1):
            run, local, reports, pauses, trigger = take(parent, first, rank)
            if not rank:
                assert local == frozen["both"]["local"]
            row = detect(parent, run, local, reports, pauses, trigger)
            row.update(first=first if rank else None, delayedVisit=rank)
            arms.append(row)
    reference = arms[0]["targetWitness"]
    (direct,) = [
        r["targetWitness"]
        for r in arms
        if r["targetWitness"] and r["targetWitness"]["kind"] == "direct"
    ]
    for u, final in zip(HOMES, (205, 189)):
        matching = [a for a in arms if a["targetWitness"]]
        er, dr = (
            next(x for x in a["identifiedEndpointReceipts"][u] if x["entry"] == final)
            for a in matching
        )
        assert all(
            er[key] == dr[key]
            for key in ["word", "peer", "entry", "credit", "ticket", "clockReports"]
        )
        for name in ["compactPrefix", "publicJournal"]:
            assert (er[name] == dr[name]) == (u == 0)
    assert reference["cut"].keys() == direct["cut"].keys()
    changed_books = []
    for u, ref in reference["cut"].items():
        other = direct["cut"][u]
        left, right = bytes.fromhex(ref["words"]), bytes.fromhex(other["words"])
        assert len(left) == len(right)
        for i, (a, b) in enumerate(zip(left, right), 1):
            if a != b:
                changed_books.append(
                    dict(
                        station=u,
                        firstDifferentEntry=ref["credit"] + ref["debit"] + i,
                        exchangeWord=a,
                        directWord=b,
                    )
                )
                break
    assert [row["station"] for row in changed_books] == [5, 8]
    mark_changes = {
        u: [
            a["entry"]
            for a, b in zip(
                reference["endpointPayments"][u],
                direct["endpointPayments"][u],
                strict=True,
            )
            if a["carried"] != b["carried"]
        ]
        for u in HOMES
    }
    assert not mark_changes[0] and mark_changes[8][0] == 184
    assert reference["ordinaryPause"] and not direct["ordinaryPause"]
    assert len(arms) == 5 and not any(a["outcome"]["direct"] for a in arms)
    targets = arms[0]["outcome"]["exchange"]
    assert any([e["legs"] for e in p] == [16, 16] for p in targets)
    return dict(
        scope="Whole level 0, seed 1777, placement 1, stock 4; one external grant at each of 0 and 8.",
        opening=parent.fingerprint(),
        referenceArchiveSHA256=sha256(BUNDLE.read_bytes()).hexdigest(),
        compactBooksWithDifferentPaymentsInMatchedPast=changed_books,
        endpointEntriesWithDifferentCarriedClockPair=mark_changes,
        arms=arms,
    )


if __name__ == "__main__":
    result = main()
    encoded = json.dumps(result, indent=2) + "\n"
    target = HERE / "direct.json"
    if args.write:
        target.write_text(encoded)
    else:
        assert target.read_text() == encoded
    print(
        "Same two receipts certify 16+16 exchanged and 20+12 direct paths "
        "on compatible local cuts. Only the exchange occurs at an ordinary service pause."
    )
    for arm in result["arms"]:
        print(
            arm["first"],
            arm["delayedVisit"],
            {key: len(hits) for key, hits in arm["outcome"].items()},
            arm["ends"],
        )
