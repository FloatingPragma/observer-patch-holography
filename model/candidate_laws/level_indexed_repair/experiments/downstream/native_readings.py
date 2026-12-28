"""Native admission, per-payment readout and receipts for the seed-1597 whole sphere."""

from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
sys.path.insert(0, str(CANDIDATE))
from continuation import advance_reserved, reserve as reserve
from engine import Settlement, prepare

N, SEED = 38, 1597


def local(bank, u, start=0):
    end = int(bank.credit[u] + bank.debit[u])
    return bank.tape[bank.start[u] + start : bank.start[u] + end]


def cold_bank():
    mesh = prepare(0, seed=SEED)
    assert np.array_equal(np.flatnonzero(mesh.active), np.arange(N)) and mesh.bea == 11
    return mesh, Settlement(mesh).advance()


def payload(bank, u):
    return [int(bank.mask[u]), bank.known[u].tolist(), bank.page[u].tolist()]


def station(bank, u):
    return dict(
        stock=int(bank.stock[u]),
        hand=int(bank.hand[u]),
        entry=int(bank.credit[u] + bank.debit[u]),
        credit=int(bank.credit[u]),
        content=payload(bank, u),
    )


def grant(bank, u):
    assert bank.settled
    received = int(bank.stock[bank.a.sink])
    advance_reserved(bank, [u], limit=0)
    path = []
    while not bank.settled:
        active = np.flatnonzero(bank.stock[:N] > 1)
        if not len(active):
            advance_reserved(bank, limit=1)
            continue
        [sender] = map(int, active)
        outgoing = int(bank.hand[sender])
        peer = int(bank.near[sender, outgoing])
        previously = int(bank.debit[sender])
        carrying = payload(bank, sender)
        pre = station(bank, peer) if peer != bank.a.sink else None
        advance_reserved(bank, limit=1)
        if int(bank.debit[sender]) == previously:
            continue
        assert int(bank.debit[sender]) == previously + 1
        entry = dict(
            sender=sender,
            peer=peer,
            sent=int(bank.sent[sender, outgoing]),
            door=outgoing,
            issue=station(bank, sender),
            outWord=int(local(bank, sender)[-1]),
            packet=carrying,
        )
        if peer != bank.a.sink:
            entry.update(
                before=pre,
                receipt=station(bank, peer),
                inWord=int(local(bank, peer)[-1]),
            )
            if {sender, peer} == {0, bank.a.bea}:
                entry["direct"] = [
                    bank.first.tolist(),
                    bank.direct.tolist(),
                    bank.offer.tolist(),
                    bank.ack.tolist(),
                ]
        path.append(entry)
    assert int(bank.stock[bank.a.sink]) == received + 1
    return path


def snapshot(z):
    return {
        k: getattr(z, k).copy() for k in ("credit", "debit", "sent", "stock", "hand")
    }


def suffix(a, z, start):
    return {
        u: dict(
            near=a.near[u].tolist(),
            priority=a.priority[u].tolist(),
            debit=int(start["debit"][u]),
            credit=int(start["credit"][u]),
            sent=start["sent"][u].tolist(),
            words=local(z, u, int(start["debit"][u] + start["credit"][u]))
            .tobytes()
            .hex(),
        )
        for u in range(N)
    }
