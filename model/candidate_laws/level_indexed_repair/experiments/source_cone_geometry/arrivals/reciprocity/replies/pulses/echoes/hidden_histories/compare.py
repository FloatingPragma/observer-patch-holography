"""An outside reader can distinguish two openings by funding one extra payment."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "outside_settle.py"))
BRANCH = SOURCE["B"]
CORE = (516, 537, 541, 542)
HANDS = ((0, 1, 1, 2), (2, 2, 0, 0))
READERS = (527, 539, 368, 284)
# Keys are (one extra unit at 542, reversed receiver priority). Values are A and B.
PINS = {
    (False, False): (
        "c87b5f068ec11e4729efcd7af04039229ebed5ab0890561cdce3d92ab5252461",
        "83dc3fefaa80e7805b3a61619569f6666047d9249f8e2ecbcf8ec0f59b5c475f",
    ),
    (False, True): (
        "5649f3fed89127844e203e2770ef7d0347f1632ac7fb105f1e8a966186a0d777",
        "96efcac3d1ff7c97a064c343f5271f93410d0540b098da6fcae1836ea4cc0e13",
    ),
    (True, False): (
        "63d0493a9806a74e95040e75fd53c2c68ea46c95cd9b3ac86c1feb0ad313aca1",
        "297ee4e0f71d837cc208bc8598ed84c6714108bde9c4c82acb3a220234c0d90f",
    ),
    (True, True): (
        "43b41ee660de75dad9c351f0ba0e2f1ee0c63b68dcf6a5a9e8ee5dff5490ecff",
        "46ea04af055e77cbc5b8295e41ecd6acb42843f210af906477d2e49612f33a47",
    ),
}


def opening(probe, priority, variant):
    """Reproduce the outside apparatus and the first encoding of zero."""
    a = BRANCH["prepare"](priority, False)
    stock = a.stock.copy()
    for u in SOURCE["O"]["ROUTE"][1:-1]:
        stock[u] += 1800
        stock[0] -= 1800
    if probe:
        stock[0] -= 1
        stock[542] += 1
    assert stock.sum() == 51000 and stock[0] >= 1
    q, code, hand = next(SOURCE["M"]["encodings"](a))
    assert q == code == 0
    hand[[275, 514, 524]] = 0
    hand[list(CORE)] = HANDS[variant]
    return replace(a, stock=stock, hand=hand)


def first_dispatch(bank, site):
    """Return the payers in order before the first issue, then its recipient."""
    payers = []
    for word in bank.words(site):
        op = int(word) & 7
        if op < 3:
            return tuple(payers), int(bank.near[site, op])
        payers.append(int(bank.priority[site, op - 3]))
    raise AssertionError("No first issue")


def check(probe, priority, reverse):
    pair = []
    for variant in range(2):
        a = opening(probe, priority, variant)
        lab = BRANCH["A"]["Settlement"](a).advance(reverse=reverse)
        assert lab.settled
        assert lab.fingerprint() == PINS[probe, priority][variant]
        pair.append(lab)

    left, right = pair
    stations = np.flatnonzero(left.a.active)
    assert len(stations) == 2550
    assert tuple(np.flatnonzero(left.a.hand != right.a.hand)) == CORE
    assert np.array_equal(left.a.stock, right.a.stock)
    assert np.array_equal(left.a.mask, right.a.mask)
    changed = [
        int(u) for u in stations if not np.array_equal(left.words(u), right.words(u))
    ]
    assert changed == sorted([*CORE, 275, 524, 539] if probe else CORE)
    for field in ("page", "credit", "debit", "sent"):
        diff = getattr(left, field) != getattr(right, field)
        assert set(np.where(diff)[0]) == set(CORE)
    for field in (
        "hand",
        "stock",
        "mask",
        "known",
        "front",
        "offer",
        "ack",
        "direct",
        "first",
    ):
        assert np.array_equal(getattr(left, field), getattr(right, field))
    clocks = [38629, 43217, 32075, 30691] if probe else [38631, 43217, 32075, 30693]
    assert left.credit[list(READERS)].tolist() == clocks

    # The inside report is read at credit one. Outside, compare who paid
    # before 539's first issue. Its clock is the number of those receipts.
    assert first_dispatch(left, 541) == ((530,), 542)
    assert first_dispatch(right, 541) == ((530,), 516)
    first, second = [first_dispatch(lab, 539)[0] for lab in pair]
    expected = (542, 522) if priority else (522, 542)
    assert first == (522,)
    assert second == (expected if probe else first)
    print(
        "Probe",
        probe,
        "reversed priority",
        priority,
        "changed books",
        changed,
        "credits",
        clocks,
        "539 first payers",
        first,
        second,
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--reverse-work"]):
        sys.exit("Enable assertions. Optional argument --reverse-work.")
    for flags in PINS:
        check(*flags, reverse=bool(sys.argv[1:]))
