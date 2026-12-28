"""A loaded receiver locally converts a distinct incoming clock pair into a further paid grant."""

from collections import Counter, defaultdict
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from native_readings import (
    N,
    SEED,
    advance_reserved,
    cold_bank,
    payload,
    reserve,
    snapshot,
    suffix,
)
from engine import totals

sys.path.insert(0, str(HERE.parents[1] / "observer_trials"))
import tickets as lineage


def confirmed_before(ledger, b, event):
    # Only journal order and transmission link endpoints. Simultaneous or
    # incomparable records fail the strict-earlier test.
    def name(e):
        return (tuple(e["ticket"]), e["op"] < 3)

    boundary = next((e for e in ledger[b] if e["op"] >= 3), None)
    if not boundary:
        return "no later receipt at B"
    pred = defaultdict(list)
    for seq in ledger.values():
        for prev, nxt in zip(seq, seq[1:]):
            pred[name(nxt)].append(name(prev))
        for e in seq:
            if e["op"] >= 3:
                pred[name(e)].append((tuple(e["ticket"]), True))
    frontier = list(pred[name(boundary)])
    done = set()
    while frontier:
        n = frontier.pop()
        if n == name(event):
            return "causally earlier"
        if n not in done:
            done.add(n)
            frontier.extend(pred[n])
    return "order unresolved or too late"


def act(opening, cold, b, a, r, source, open_gate):
    bank = reserve(cold, [source, r])
    trigger_side = int(cold.hand[a])
    target_ticket = int(cold.sent[a, trigger_side]) + 1
    reference = cold.known[a].tolist()
    advance_reserved(bank, [source], limit=0)
    reading = None
    while not bank.settled:
        [payer] = map(int, np.flatnonzero(bank.stock[:N] > 1))
        side = int(bank.hand[payer])
        receiver = int(bank.near[payer, side])
        packet = payload(bank, payer)
        before = int(bank.debit[payer])
        advance_reserved(bank, limit=1)
        if before == bank.debit[payer]:
            continue
        ordinal = int(bank.sent[payer, side])
        if (payer, side, ordinal) == (a, trigger_side, target_ticket):
            assert receiver == r and reading is None
            reading = dict(
                paid=[payer, side, ordinal],
                credit=int(bank.credit[r]),
                openingComparison=reference,
                arrived=packet[1],
                retained=bank.known[r].tolist(),
            )
        if reading is not None and payer == r:
            break
    assert (
        reading is not None
        and payer == r
        and receiver not in (a, b, r)
        and receiver < N
    )
    funded = open_gate and reading["arrived"] != reference
    old = snapshot(bank)
    assert not bank.settled
    advance_reserved(bank, [r] if funded else [])
    new_grants = [source, r] if funded else [source]
    stock = opening.stock.copy()
    for u in new_grants:
        stock[u] += 1
    expected = totals(replace(opening, stock=stock))
    assert all(
        np.array_equal(getattr(bank, k), v)
        for k, v in zip(("stock", "hand", "sent"), expected, strict=True)
    )
    grants = [receiver, r] if funded else [receiver]
    segment = dict(grants=grants, local=suffix(opening, bank, old))
    result = dict(
        source=source,
        enabled=open_gate,
        triggered=funded,
        reading=reading,
        originalAt=receiver,
        triggerIssue=[r, side, ordinal],
        close=bank.fingerprint(),
        book=segment,
    )
    if funded:
        path = lineage.follow(segment, opening.sink, r)
        ledger, receipts = lineage.books(segment, opening.sink)
        candidates = []
        for leg in path["route"]:
            issue = leg["issue"]
            destination = issue["peer"]
            if destination == b:
                break
            if destination in (a, r) or destination >= N:
                continue
            h, index, _ = receipts[tuple(issue["ticket"])]
            witness = ledger[h][index]
            status = confirmed_before(ledger, b, witness)
            candidates.append(dict(receive=witness, order=status))
        result.update(
            path=[p["issue"]["ticket"] for p in path["route"]],
            end=path["end"],
            at=path["at"],
            mixedWitness=path.get("event"),
            remote=candidates,
        )
    return result


def main():
    filed = json.loads(gzip.decompress((HERE / "flights.json.gz").read_bytes()))
    opening, cold = cold_bank()
    rows = []
    for entry in filed["rows"]:
        if not entry["opposite"] or not entry["unequalAtFirst"]:
            continue
        b, a, r = (entry[k] for k in ("b", "a", "r"))
        arms = []
        for u in (b, a):
            active = act(opening, cold, b, a, r, u, True)
            sham = act(opening, cold, b, a, r, u, False)
            assert active["reading"] == sham["reading"]
            assert active["triggered"] == (u == b)
            if not active["triggered"]:
                assert active["book"] == sham["book"]
            arms.extend([active, sham])
        rows.append(dict(sourcePair=[b, a], gate=r, arms=arms))
    output = dict(
        seed=SEED,
        opening=cold.fingerprint(),
        planSHA256=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        rows=rows,
    )
    data = json.dumps(output, separators=(",", ":")).encode()
    assert data == gzip.decompress((HERE / "amplified.json.gz").read_bytes())
    for r in rows:
        a = r["arms"][0]
        print(
            r["sourcePair"],
            r["gate"],
            len(a["path"]),
            a["end"],
            Counter(p["order"] for p in a["remote"]),
            a["remote"][:1],
        )


if __name__ == "__main__":
    main()
