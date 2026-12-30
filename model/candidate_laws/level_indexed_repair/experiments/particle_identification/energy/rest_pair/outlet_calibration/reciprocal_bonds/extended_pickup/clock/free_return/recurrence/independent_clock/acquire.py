"""Resume the original B collar and buy a separately funded reference turn at I."""

from ctypes import byref
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
SOURCE, LAB = OLD["SOURCE"], OLD["LAB"]
N, K, B, MOTOR, P, Q = OLD["N"], OLD["K"], OLD["B"], 32674315, 32670725, 32670726
load = SOURCE["READ"]["load"]
current = LAB["current"]


def prepare(panel, opening, reference):
    w, priority, reverse = map(int, panel.split("/"))
    base, ids = LAB["REST"]["opening"](w, priority, "normal", True)
    body, cap = LAB["restored"](base, ids, "flight", "B")
    pred = opening["singles"]["flight"]
    bank = SOURCE["copy"](body)
    assert cap == pred["capture"] and SOURCE["survey"](bank) == pred["start"]
    for u in opening["fill"]:
        bank.funds(u, 1)
    assert (
        SOURCE["settle"](bank, reverse) == pred["paid"]
        and SOURCE["survey"](bank) == pred["final"]
    )
    bank = OLD["copy"](bank)
    start = current(bank)
    jobs = []
    for u in (OLD["Z"], OLD["F"]):
        bank.funds(u, 1)
    bank.face(K, N, jobs)
    for u, v in OLD["SIDES"]:
        bank.face(u, v, jobs)
    assert jobs == reference["jobs"] and bank.pages(start) == reference["setup"]
    assert OLD["survey"](bank) == reference["survey"]
    assert {
        str(bank.names[i]): [int(bank.b.stock[i]), int(bank.b.hand[i])]
        for i in np.flatnonzero(bank.b.stock[:-1])
    } == reference["residents"]
    return bank


def advance(bank, reverse, limit):
    b = bank.b
    assert (
        bank.engine.advance(
            byref(bank.view), b.a.sink, b.a.bea, b.front.shape[1], reverse, limit
        )
        == 0
    )


def settle(bank, reverse):
    b = bank.b
    debits = b.sent.copy()
    expected = (
        LAB["P"]
        .Settlement(
            replace(b.a, stock=b.stock.copy(), hand=b.hand.copy(), mask=b.mask.copy())
        )
        .expected
    )
    b.progress[1] = 0
    advance(bank, reverse, -1)
    assert int(b.progress[1]) == 2
    assert all(
        np.array_equal(x, y)
        for x, y in zip((b.stock, b.hand, b.sent - debits), expected, strict=True)
    )


def trial(original, case, reverse):
    bank = OLD["copy"](original)
    start = current(bank)
    jobs = []

    def grant(u, n):
        bank.funds(u, n)
        jobs.append(["fund", u, n])

    def park(u):
        bank.park(u)
        jobs.append(["park", u])

    def sale(u, *, collect=True):
        before = current(bank)
        action = np.array([bank.ids[u]], dtype=np.int32)
        b = bank.b
        status = bank.engine.mounted(
            byref(bank.view), b.a.sink, b.a.bea, b.front.shape[1], action.ctypes.data, 1
        )
        if status == 8:
            assert np.array_equal(before, current(bank))
            jobs.append(["refused", u])
            return None
        assert status == 0
        receipt = bank.ticket(u)
        jobs.append(["issue", receipt])
        if collect:
            park(receipt[1])
        return receipt[1]

    def remote():
        grant(P, 1)
        assert sale(P) == Q

    if case.startswith("free/"):
        _, arm, dose = case.split("/")
        if arm == "motor":
            park(N)
        grant(MOTOR, int(dose))
        settle(bank, reverse)
        return dict(jobs=jobs, books=bank.pages(start))
    quiet = case == "clock_only"
    cut = start
    if quiet:
        park(N)
    if case.startswith("separate") or case == "bare":
        if case == "separate_early":
            remote()
        elif case == "separate_withheld":
            assert sale(P) is None
        free_start = current(bank)
        settle(bank, reverse)
        science = bank.pages(free_start)
        if case == "separate_late":
            remote()
        return dict(jobs=jobs, science=science, books=bank.pages(start))

    if not quiet:
        # The admitted science grant is the only movable work in the collar.
        # The remote apparatus budget stays in the laboratory until its request.
        bank.b.progress[1] = 0
        while bank.b.credit[bank.ids[B]] == original.b.credit[original.ids[B]]:
            assert bank.b.progress[1] < 2
            advance(bank, reverse, 1)
        assert bank.ticket(N)[1] == B
    prefix = bank.pages(cut)
    cut = current(bank)
    grant(B, 3)
    recipients = []
    for _ in range(3):
        # Leave the probe's signed request uncollected only in the disturbance arm.
        bdest = sale(B, collect=False)
        recipients.append(bdest)
        if not (case == "disturbed" and bdest == MOTOR):
            park(bdest)
    assert recipients[0] == N and recipients[1] == MOTOR
    turns = 2 if case == "two_turns" else 1
    if case == "withheld":
        assert sale(MOTOR) is None
    else:
        grant(MOTOR, 3 * turns)
        for _ in range(turns):
            destinations = [sale(MOTOR) for _ in range(3)]
            assert destinations[-1] == B and destinations.count(B) == 1
    stage = bank.pages(cut)
    cut = current(bank)
    # An unanswered request needs a separate, explicitly released control copy.
    # No native issue is permitted at B while the protocol is awaiting its reply.
    settle(bank, reverse)
    tail = bank.pages(cut)
    return dict(
        jobs=jobs, prefix=prefix, stage=stage, tail=tail, books=bank.pages(start)
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    upstream = load(HERE.parents[3] / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    data = {}
    for key in sorted(old):
        reverse = int(key[-1])
        bank = prepare(key, upstream[key], old[key]["flight/both"])
        trials = {
            case: trial(bank, case, reverse)
            for case in (
                "bare",
                "separate_early",
                "separate_late",
                "separate_withheld",
                "one_turn",
                "two_turns",
                "withheld",
                "clock_only",
                "disturbed",
                "free/both/3",
                "free/motor/3",
                "free/both/6",
                "free/motor/6",
            )
        }
        assert trials["bare"]["books"] == old[key]["flight/both"]["books"]
        data[key] = trials
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced all independent-clock trials on eight original collars.")


if __name__ == "__main__":
    main()
