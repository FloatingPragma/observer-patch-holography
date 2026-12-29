"""Repeat the parked four-station comparison on complete native Levels 0 and 1.

The small source supplies only the final payer's deposit. Both archived long
flight senses share this comparison. The long flight and the formation rate
of the targets in a freely evolving late sphere are outside its domain.
"""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BIG = run_path(str(HERE / "read.py"))
SITES = J, A, B, C = BIG["SITES"]
D, N = BIG["D"], BIG["N"]
peers, ticket = BIG["peers"], BIG["OPEN"]["ticket"]
attempt = run_path(str(HERE.parents[2] / "photon/loss/acquire.py"))["attempt"]
sys.path.insert(0, str(HERE.parents[4]))
from engine import Settlement, prepare  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402


def embedding(mesh):
    # The same orientation is used throughout each three-door chart. At a
    # new station the already mapped contact fixes the cyclic offset.
    sites = {J: 0}
    for u, anchor in ((J, None), (A, J), (B, J), (C, J), (D, A)):
        row = list(map(int, mesh.near[sites[u]]))
        assert len(set(row)) == 3 and mesh.sink not in row
        offset = (
            0 if anchor is None else row.index(sites[anchor]) - peers(u).index(anchor)
        )
        for k, v in enumerate(peers(u)):
            assert sites.setdefault(v, row[(k + offset) % 3]) == row[(k + offset) % 3]
    assert len(sites) == len(set(sites.values())) == 12
    return sites


def paid_words(bank, sites, u, v):
    # Decode the small sphere's own two books before expressing the
    # contact in the Level 202 observer's cyclic-door convention.
    payer, payee = sites[u], sites[v]
    sent, received = int(bank.words(payer)[-1]), int(bank.words(payee)[-1])
    assert bank.near[payer, sent] == payee and 3 <= received < 6
    assert bank.priority[payee, received - 3] == payer
    return ticket(u, v)[2:]


def assay(bank, sites, inverse, u):
    station = sites[u]
    copy = reserve(bank, [station, station])

    def pay():
        if not attempt(copy, station):
            return None
        door = int(copy.words(station)[-1])
        payee = inverse[int(copy.near[station, door])]
        return paid_words(copy, sites, u, payee)

    previous = []
    while (event := pay()) is not None:
        previous.append(event)
    for n in (1, 2):
        advance_reserved(copy, [station], limit=0)
        if (event := pay()) is not None:
            return [previous, n, event]
    raise AssertionError("Two grants did not buy a task")


def sample(bank, sites, inverse):
    return {
        "clocks": [
            [int(bank.credit[sites[u]]), int(bank.debit[sites[u]])] for u in SITES
        ],
        "prices": [assay(bank, sites, inverse, u) for u in SITES],
    }


def launch_from_cut(mesh, sites, condition, second, third, first):
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for u, n in ((A, 0), (N, 0), (B, second), (C, third)):
        stock[sites[u]] = n
    landing = N if condition == "diverted" else A
    for u, v in ((D, landing), (A, J), (B, J), (C, J), (J, first)):
        hand[sites[u]] = list(mesh.near[sites[u]]).index(sites[v])
    original = Settlement(
        replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert original.settled and not original.credit.any() and not original.debit.any()
    add = [] if condition == "dark" else [sites[D]]
    bank = reserve(original, add)
    advance_reserved(bank, add)
    assert bank.settled and bank.credit.sum() == bank.debit.sum() == len(add)
    if add:
        assert bank.debit[sites[D]] == bank.credit[sites[landing]] == 1
        paid_words(bank, sites, D, landing)
    return bank


def scan(parked, sites, launch):
    inverse = {v: u for u, v in sites.items()}
    grant = [sites[J]] if launch else []
    bank = reserve(parked, grant)
    first = sample(bank, sites, inverse)
    advance_reserved(bank, grant, limit=0)
    admitted = sample(bank, sites, inverse)
    steps, suffix = [], {}
    while not bank.settled:
        sent, received = bank.debit.copy(), bank.credit.copy()
        bank.advance(limit=1)
        senders = np.flatnonzero(bank.debit != sent)
        receivers = np.flatnonzero(bank.credit != received)
        if not len(senders):
            assert not len(receivers)
            continue
        (payer,), (payee,) = senders, receivers
        u, v = inverse[int(payer)], inverse[int(payee)]
        assert u in SITES and v in SITES
        out, inc = paid_words(bank, sites, u, v)
        for w, k in ((u, out), (v, inc)):
            suffix.setdefault(str(w), bytearray()).append(k)
        steps.append(
            {
                "ticket": [
                    u,
                    v,
                    out,
                    inc,
                    int(bank.debit[payer]),
                    int(bank.credit[payee]),
                ],
                "after": sample(bank, sites, inverse),
            }
        )
    # Check the entire sphere, including its sink, against the flight cut.
    assert (
        int((bank.debit - parked.debit).sum())
        == int((bank.credit - parked.credit).sum())
        == len(steps)
    )
    assert not bank.stock[bank.a.sink]
    return {
        "before": first,
        "admitted": admitted,
        "steps": steps,
        "suffix": {u: raw.hex() for u, raw in suffix.items()},
        "clear": sample(bank, sites, inverse),
    }


def check(level, reference):
    mesh = prepare(level, placement=1, stock=1)
    assert mesh.sink == 40 * 4**level and len(mesh.names) == 20 * 4**level
    sites = embedding(mesh)
    count = 0
    for condition in ("caught", "diverted", "dark"):
        settings = [(b, 0, v) for b in (0, 1) for v in (A, B)] + [
            (0, c, C) for c in (0, 1)
        ]
        for second, third, first in settings:
            parked = launch_from_cut(mesh, sites, condition, second, third, first)
            for launch in (0, 1):
                result = scan(parked, sites, launch)
                for sense in (-1, 1):
                    label = BIG["LABEL"][first]
                    key = f"{sense}/{condition}/{second}/{third}/{label}/{launch}"
                    assert result == reference["rows"][key], (level, key)
                    count += 1
    assert count == len(reference["rows"]) == 72
    return [sites[u] for u in (*SITES, D, N)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = BIG["load"](HERE / "books.json.gz")
    for level in (0, 1):
        stations = check(level, data)
        print(
            f"Complete Level {level}: J,A,B,C,D,N = {stations}; 36 native scans match all 72 parked Level 202 records."
        )
