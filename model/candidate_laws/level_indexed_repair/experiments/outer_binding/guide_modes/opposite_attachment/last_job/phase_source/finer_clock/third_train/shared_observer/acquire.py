"""Use 33's incoming payments from 52 on two preparations of the same five-door passage."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
TRANSFER = run_path(str(HERE.parent / "transfer.py"))
GDIR = TRANSFER["LAW"] / TRANSFER["GRAVITY"]
GRAVITY = run_path(str(GDIR / "acquire.py"))
PARTICLE = run_path(str(HERE.parents[2] / "acquire.py"))
G, PAY = PARTICLE["G"], PARTICLE["PAY"]
DOSES = (0, 1, 3, 4, 6, 7)


def prepare(name):
    if name == "gravity":
        return GRAVITY["LAB"]["opening"]()
    n = int(name)
    bank = PARTICLE["LAB"]["mount"](n, PARTICLE["REF"]["PATH"], skip_first=True)[0]
    return PARTICLE["change"](bank, "short", n)[0]


def acquire(parent, gravity, amount, reverse, later=False, *, until=None):
    grants = {52: amount}
    if gravity:
        grants.update({9: 1, 14: 1})
    bank = G["reserve"](parent, grants)
    base = bank.credit + bank.debit
    funding = {}
    parked = []

    def pay(u, n):
        if n:
            cut = int(bank.credit[u] + bank.debit[u] - base[u])
            funding.setdefault(str(u), []).append([cut, n])
            G["advance_reserved"](bank, {u: n}, limit=0)

    if gravity:
        # The earlier gravity entry at 14 is exactly the registered two-entry local prefix.
        pay(9, 1)
        required = run_path(str(GDIR / "clock_sweep/protocol.py"))["cases"]()["14/2"][1]
        while list(bank.words(14)[base[14] :]) != required:
            current = list(bank.words(14)[base[14] :])
            assert current == required[: len(current)] and not bank.settled
            bank.advance(limit=1, reverse=reverse)
        pay(14, 1)
    else:
        assert PAY["mounted"](bank, [195]) == 0 and bank.stock[240] == 2
        pay(240, 1)

    launched = triggered = False
    for _ in range(2000):
        if np.all(bank.stock[: bank.a.sink] <= 1):
            break
        buyer_pos = int(bank.credit[195] + bank.debit[195])
        at31 = int(bank.credit[31] + bank.debit[31])
        at14 = int(bank.credit[14] + bank.debit[14])
        bank.advance(limit=1, reverse=reverse)
        if not launched:
            launched = bank.a.near[31].tolist().index(14) in bank.words(31)[at31:]
        if (
            launched
            and not triggered
            and (
                not later or bank.a.near[14].tolist().index(29) in bank.words(14)[at14:]
            )
        ):
            triggered = True
            pay(52, amount)
        if not gravity:
            for j, w in enumerate(bank.words(195)[buyer_pos:], buyer_pos):
                if 3 <= w < 6 and int(bank.a.priority[195, w - 3]) in (152, 242):
                    PARTICLE["LAB"]["park"](bank, 195)
                    parked.append([195, int(j - base[195])])
        if until is not None and until(bank, base):
            return bank, base
    else:
        raise AssertionError("Unsettled jobs")
    if until is not None:
        raise AssertionError("The requested local cut was not reached")
    assert triggered
    return dict(books=PAY["words"](bank, base), grants=funding, parked=parked)


def run(later, alternate=False):
    rows, chart, openings = {}, {}, {}
    for name in ("gravity", "356", "358"):
        bank = prepare(name)
        openings[name] = dict(
            stock=np.flatnonzero(bank.stock[: bank.a.sink]).tolist(),
            extra=np.flatnonzero(bank.stock[: bank.a.sink] > 1).tolist(),
            hands={
                str(i): int(bank.hand[i])
                for i in np.flatnonzero(bank.hand[: bank.a.sink])
            },
        )
        assert int(bank.stock[: bank.a.sink].max()) <= 2
        rows[name] = {}
        tested = (0, 3 if name == "gravity" else 4) if later else DOSES
        if alternate:
            tested = (4 if name == "gravity" else 3,)
        for amount in tested:
            forward = acquire(bank, name == "gravity", amount, False, later)
            backward = acquire(bank, name == "gravity", amount, True, later)
            assert forward == backward
            rows[name][str(amount)] = forward
            for home in set(forward["books"]) | {"52"}:
                u = int(home)
                entry = [bank.a.near[u].tolist(), bank.a.priority[u].tolist()]
                assert chart.setdefault(home, entry) == entry
    return dict(runs=rows, chart=chart, openings=openings, sink=int(bank.a.sink))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to write a new archive.")
    for name, later, alternate in (
        ("books.json.gz", False, False),
        ("later.json.gz", True, False),
        ("same_funding.json.gz", True, True),
    ):
        raw = json.dumps(
            run(later, alternate), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / name
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as fp:
                fp.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("27 native trials agree under both service enumerations.")
