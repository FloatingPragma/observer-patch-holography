"""Measure the first incoming and outgoing occupations at a passive three-door gate."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [str(LAW), str(LAW / "observer_trials")]
from continuation import advance_reserved, reserve
from engine import Settlement, prepare
from tickets import books


def select(seed):
    for level in (0, 1):
        parent = Settlement(
            prepare(level=level, seed=seed, placement=1, stock=4)
        ).advance()
        eligible = []
        for u in np.flatnonzero(parent.a.active).tolist():
            neighbours = parent.near[u].tolist()
            if len(set(neighbours)) == 3 and all(
                v < parent.a.sink and parent.near[v, parent.hand[v]] == u
                for v in neighbours
            ):
                eligible.append(u)
        if eligible:
            return level, parent, eligible


def all_books(parent, run):
    return {
        str(u): dict(
            credit=int(parent.credit[u]),
            debit=int(parent.debit[u]),
            sent=parent.sent[u].tolist(),
            near=parent.near[u].tolist(),
            priority=parent.priority[u].tolist(),
            words=run.words(u)[int(parent.credit[u] + parent.debit[u]) :]
            .tobytes()
            .hex(),
        )
        for u in np.flatnonzero(parent.a.active).tolist()
    }


def read(parent, gate, sources):
    run = reserve(parent, sources)
    advance_reserved(run, sources, limit=0)
    packets = {}
    # One passive visit clears all newly received surpluses. Record the actual
    # pre-issue payload at every first-burst gate contact, including all originals.
    while not run.settled and run.debit[gate] == parent.debit[gate]:
        prior = run.credit + run.debit
        known = run.known.copy()
        pages = run.page.copy()
        masks = run.mask.copy()
        run.advance(limit=1)
        for i in range(prior[gate], run.credit[gate] + run.debit[gate]):
            word = int(run.words(gate)[i])
            op = word & 7
            payer = int(run.priority[gate, op - 3]) if op >= 3 else gate
            assert word >> 3 == masks[payer]
            packets[i + 1] = dict(
                word=word,
                marks=known[payer].tolist(),
                originalPages=pages[payer].tolist(),
            )
    run.advance()
    case = dict(local=all_books(parent, run), grants=sources)
    ledger, receipts = books(case, parent.a.sink)
    log = ledger[gate]
    for u, journal in ledger.items():
        if u in sources:
            continue
        occupied = set()
        for event in journal:
            assert 0 <= event["after"] <= 3
            if event["op"] < 3:
                occupied.clear()
            else:
                assert event["peer"] not in occupied
                occupied.add(event["peer"])
    if not sources:
        assert all(not l for l in ledger.values())
        return dict(
            sources=[],
            input=[],
            output=[],
            maxHeld=0,
            fullOutput=[],
            twoEndReceipts=[],
            repeatedContact=None,
        )
    initial = [e for e in log if e["version"] in packets]
    intake = [e for e in initial if e["op"] >= 3]
    payouts = [e for e in initial if e["op"] < 3]
    assert initial == intake + payouts and len(intake) == len(payouts) == len(
        set(sources)
    )
    assert all(e["credit"] == intake[-1]["credit"] for e in payouts)
    assert {e["peer"] for e in intake} == set(sources)
    assert (
        all(e["after"] == i for i, e in enumerate(intake, 1))
        and payouts[-1]["after"] == 0
    )
    assert tuple(e["op"] for e in payouts) == tuple(
        (int(parent.hand[gate]) + i) % 3 for i in range(len(payouts))
    )
    # Validate both ends independently using their own appearances in the ledger.
    issues = {e["ticket"]: e for l in ledger.values() for e in l if e["op"] < 3}

    def receipt(e):
        station, k, _ = receipts[e["ticket"]]
        return ledger[station][k]

    def row(e):
        return dict(
            home=e["site"],
            entry=e["version"],
            credit=e["credit"],
            ticket=list(e["ticket"]),
            peer=e["peer"],
        )

    for e in intake + payouts:
        assert issues[e["ticket"]]["peer"] == receipt(e)["site"]
    # A repeat on a particular door before the first obligations are paid
    # would contradict the passive ordinary-service prediction.
    repeat = None
    for u in sorted(set(sources)):
        visits = [e for e in log if e["op"] >= 3 and e["peer"] == u]
        for first, second in zip(visits, visits[1:]):
            between = [
                q
                for q in log
                if first["version"] < q["version"] < second["version"] and q["op"] < 3
            ]
            assert between
            if repeat is None:
                repeat = dict(
                    fromHome=u,
                    first=row(first),
                    paidBetween=row(between[0]),
                    next=row(second),
                )
    return dict(
        sources=sources,
        input=[
            dict(
                row(e),
                payer=row(issues[e["ticket"]]),
                balance=e["after"],
                **packets[e["version"]],
            )
            for e in intake
        ],
        output=[row(e) for e in payouts],
        maxHeld=intake[-1]["after"],
        fullOutput=[dict(row(e), **packets[e["version"]]) for e in payouts],
        twoEndReceipts=[row(receipt(e)) for e in payouts],
        repeatedContact=repeat,
    )


def groups(arms, field):
    out = {}
    for arm in arms:
        label = json.dumps(arm[field], sort_keys=True)
        out.setdefault(label, []).append(arm["sources"])
    return list(out.values())


def experiment(seed):
    level, parent, eligible = select(seed)
    assert np.all(parent.stock[np.flatnonzero(parent.a.active)] == 1)
    gate = eligible[0]
    neighbours = sorted(parent.near[gate].tolist())
    assert gate not in (0, parent.a.bea) and all(
        u not in (0, parent.a.bea) for u in neighbours
    )
    menus = [list(pair) for n in range(4) for pair in combinations(neighbours, n)]
    subsets = [read(parent, gate, m) for m in menus]
    controls = [read(parent, gate, [u] * n) for u in neighbours for n in (2, 3)]
    sectors = {}
    for n in range(4):
        arm = [r for r in subsets if r["maxHeld"] == n]
        assert len({tuple(e["peer"] for e in r["input"]) for r in arm}) == len(arm)
        assert len(groups(arm, "output")) == 1
        sectors[n] = dict(
            incidentPatterns=len(arm),
            equalFullEmittedFrames=groups(arm, "fullOutput"),
            equalPayeeReceiptReadings=groups(arm, "twoEndReceipts"),
        )
    assert all(r["maxHeld"] == 1 for r in controls)
    # With exactly two enrolled units, either payee knows whether it made a
    # local debit before its first return. The third bit follows from the dose.
    pair_decoder = []
    for r in subsets:
        if r["maxHeld"] != 2:
            continue
        readouts = r["twoEndReceipts"]
        identified = set()
        readers = set()
        for e in readouts:
            u = e["home"]
            readers.add(u)
            own_cold = int(parent.credit[u] + parent.debit[u])
            assert e["credit"] == parent.credit[u] + 1
            local_debits = e["entry"] - own_cold - 1
            assert local_debits in (0, 1)
            if local_debits:
                identified.add(u)
        (unread,) = set(neighbours) - readers
        if len(identified) == 1:
            identified.add(unread)
        assert sorted(identified) == r["sources"]
        pair_decoder.append(
            dict(
                receiverEntry=[e["entry"] for e in readouts],
                inferredIncoming=sorted(identified),
            )
        )
    # With a third donor admitted, the first two payees alone miss it.
    (triple,) = [r for r in subsets if r["maxHeld"] == 3]
    (matched,) = [
        r
        for r in subsets
        if r["maxHeld"] == 2 and r["twoEndReceipts"] == triple["twoEndReceipts"][:2]
    ]
    assert len(sectors[2]["equalFullEmittedFrames"]) == (1 if seed == 1777 else 2)
    return dict(
        seed=seed,
        level=level,
        fingerprint=parent.fingerprint(),
        eligible=eligible,
        gate=gate,
        startingGateEntry=int(parent.credit[gate] + parent.debit[gate]),
        startingGateCredit=int(parent.credit[gate]),
        intakePriority=parent.priority[gate].tolist(),
        neighbours=neighbours,
        sectors=sectors,
        twoPayeeDecoder=pair_decoder,
        thirdSourceControlWithSameTwoReceipts=matched["sources"],
        subsetArms=subsets,
        repeatedSourceControls=controls,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = [experiment(s) for s in (1777, 1901)]
    serialized = json.dumps(data, indent=2) + "\n"
    path = HERE / "records.json"
    if args.write:
        path.write_text(serialized)
    else:
        assert serialized == path.read_text()
    for run in data:
        print(
            run["seed"],
            run["gate"],
            "same full two-output frames",
            run["sectors"][2]["equalFullEmittedFrames"],
            "receipt entries at payees",
            run["sectors"][2]["equalPayeeReceiptReadings"],
        )


if __name__ == "__main__":
    main()
