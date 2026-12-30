"""Run the two independently funded branches on an ordinary complete sphere."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "acquire.py"))
L = B["LAB"]
C, E = 389, 390
reserve, admit, mark, words = L["reserve"], L["admit"], L["mark"], L["words"]
attempt = B["attempt"]


def rig(turn, withdrawal, returning=False):
    mesh = L["prepare"](2, stock=1, seed=1478)

    def peers(u):
        return list(map(int, mesh.near[u]))

    def from_door(u, v, d):
        return peers(u)[(peers(u).index(v) + d) % 3]

    s = from_door(E, C, -1)
    y = from_door(E, C, 1)
    t = from_door(s, E, -1)
    away = from_door(C, E, 1)
    third = from_door(C, E, 2)
    roles = (E, C, s, t, y, away, third)
    assert len(set(roles)) == len(roles) and mesh.sink not in roles
    stock, hand, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stock[[C, y, away, third]] = 0
    for u, v in (
        (E, C if withdrawal == "probe" else s),
        (s, t),
        (t, s),
        (C, away if turn else E),
    ):
        hand[u] = peers(u).index(v)
    if returning:
        stock[away] = 1
        hand[away] = peers(away).index(C)
    mask[:] = 0
    mask[s], mask[C] = 1, 2
    return L["Settlement"](
        replace(mesh, stock=stock, hand=hand, mask=mask)
    ).advance(), roles


def metered(bank, u, q):
    meter = reserve(bank, {u: q})
    start = mark(meter)
    admit(meter, {u: q}, limit=0)
    for _ in range(q):
        assert attempt(meter, u)
    before = int(mark(meter)[u])
    assert not attempt(meter, u) and before == int(mark(meter)[u])
    return dict(funded=[u, int(start[u]), q], books=words(meter, start), refused=before)


def trial(q, turn, withdrawal, reverse, traffic=False, returning=False):
    initial, roles = rig(turn, withdrawal, returning)
    e, c, s, t, y, away, third = roles
    count = 1 if withdrawal else 2
    loc = e if traffic else c
    budget = Counter({e: count})
    budget[loc] += q
    bank = reserve(initial, budget)
    admit(bank, {e: count}, limit=0)
    answer = None
    ledger = []
    assay = None
    for _ in range(24):
        before = mark(bank)
        bank.advance(limit=1, reverse=reverse)
        book = words(bank, before)
        if book:
            ledger.append(book)
        if answer is None and bank.credit[c]:
            answer = [
                len(ledger),
                int(bank.credit[c]),
                int(bank.debit[c]),
                int(bank.credit[s]),
            ]
            assay = metered(bank, c, q)
            version = int(mark(bank)[loc])
            prior = bank.funding_log.get((loc, version), ())
            admit(bank, {loc: q}, limit=0)
            assert bank.funding_log.get((loc, version), ()) == prior + (
                (q,) if q else ()
            )
        if bank.settled or bank.credit[s] >= 3 or bank.debit[e] >= 4:
            break
    return dict(
        roles=roles, launched=[e, count], answer=answer, source_bid=assay, halves=ledger
    )


def acquire():
    data = {}
    for q in (0, 1, 3):
        for turn in (0, 1):
            for rest in ("", "probe", "source"):
                row = trial(q, turn, rest, False)
                assert row == trial(q, turn, rest, True)
                data[f"{q}/{turn}/{rest or 'both'}"] = row
    for q in (1,):
        row = trial(q, 0, "", False, True)
        assert row == trial(q, 0, "", True, True)
        data["substitute"] = row
    return data


def second():
    data = {}
    for q in (0, 3):
        for turn in (0, 1):
            for w in ("", "probe"):
                row = trial(q, turn, w, False, returning=True)
                assert row == trial(q, turn, w, True, returning=True)
                data[f"{q}/{turn}/{w or 'both'}"] = row
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--second"],
        ["--second", "--record"],
    ):
        raise SystemExit("Enable assertions.")
    late = "--second" in sys.argv
    data = json.dumps(
        second() if late else acquire(), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / ("second.json.gz" if late else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("All in-flight releases match in both service orders.")
