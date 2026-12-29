"""Price the same freely travelling work at the recorded 47 and 13 encounters."""

from argparse import ArgumentParser
from array import array
import ctypes
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
FLIGHTS = HERE.parents[3]
science = run_path(str(FLIGHTS / "acquire.py"))
books = run_path(str(FLIGHTS / "read.py"))
# The native acquisition places its own engine on the import path.
from engine import FIELDS, View, native  # noqa: E402

reserve = science["reserve"]
admit = science["advance_reserved"]
versions = science["checkpoint"]
since = science["since"]


def pay(bank, stations):
    science["pay"](bank, array("i", stations))


def try_one(bank, home):
    action = array("i", [home])
    view = View(*(getattr(bank, name).ctypes.data for name in FIELDS))
    return native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        action.buffer_info()[0],
        1,
    )


def ticket(bank, payer, receiver):
    word = int(bank.words(payer)[-1])
    side = word & 7
    receipt = int(bank.words(receiver)[-1])
    assert side < 3 and int(bank.near[payer, side]) == receiver
    assert receipt & 7 == 3 + list(bank.priority[receiver]).index(payer)
    assert word >> 3 == receipt >> 3
    ordinal = int(np.count_nonzero((bank.words(payer) & 7) == side))
    return [payer, side, ordinal]


def price(parent, home):
    bank = reserve(parent, [home])
    start = versions(bank)
    status = try_one(bank, home)
    if status:
        assert status == 8 and since(bank, start) == {}
        admit(bank, [home], limit=0)
        pay(bank, [home])
    issued = since(bank, start)
    assert len(issued) == 2 and all(len(word) == 2 for word in issued.values())
    (payee,) = (int(h) for h in issued if int(h) != home)
    return [int(bool(status)), ticket(bank, home, payee), payee]


def prefix_counters(parent, stations):
    counters = {}
    for h in set(stations):
        sides = parent.words(h) & 7
        counters[h] = {
            "near": list(map(int, parent.near[h])),
            "priority": list(map(int, parent.priority[h])),
            "debit": int(parent.debit[h]),
            "credit": int(parent.credit[h]),
            "hand": int(parent.hand[h]),
            "sent": [int(np.count_nonzero(sides == i)) for i in range(3)],
        }
    return counters


def compare(parent, path, legs, start, stop, checks):
    caller, first = path[start : start + 2]
    assert caller == path[stop] and caller not in path[start + 1 : stop]
    active = list(map(int, np.flatnonzero(parent.a.active)))
    blank = reserve(parent, {})
    clock = versions(blank)
    # Hold the caller. Every other working station attempts its next task.
    assert all(try_one(blank, h) == 8 for h in active if h != caller)
    assert since(blank, clock) == {}
    actual, replacement = reserve(parent, {}), reserve(parent, [first])
    admit(replacement, [first], limit=0)
    assert replacement.funding_log[first, int(clock[first])][-1] == 1
    readings = {}
    previous = start
    for cut in sorted(checks):
        pay(actual, path[previous:cut])
        pay(replacement, path[max(previous, start + 1) : cut])
        for site, expected, substituted in checks[cut]:
            a, b = price(actual, site), price(replacement, site)
            assert (a[0], b[0]) == (expected, substituted)
            readings[f"{cut}/{site}"] = [a, b]
        previous = cut
    assert previous == stop
    changed = []
    for h in active:
        n = int(clock[h])
        full = actual.words(h)
        alt = replacement.words(h)
        assert np.array_equal(full[:n], alt[:n])
        if h in (caller, first):
            assert np.array_equal(full[n + 1 :], alt[n:])
            changed.append([h, len(full), len(alt)])
        else:
            assert np.array_equal(full, alt)
    prefix = prefix_counters(parent, path[start : stop + 1])
    original_path, original_legs = books["Reader"](prefix).read(
        since(actual, clock), caller
    )
    assert original_path == path[start : stop + 1] and original_legs == legs[start:stop]
    copy_path, copy_legs = books["Reader"](prefix).read(
        since(replacement, clock), first
    )
    assert copy_path == original_path[1:] and len(copy_legs) == len(original_legs) - 1
    for (ticket_a, issue_a, receipt_a), (ticket_b, issue_b, receipt_b) in zip(
        original_legs[1:], copy_legs, strict=True
    ):
        assert ticket_a == ticket_b
        for event_a, event_b in ((issue_a, issue_b), (receipt_a, receipt_b)):
            h, version, credit = event_a
            assert event_b == (
                h,
                version - int(h in (caller, first)),
                credit - int(h == first),
            )
    payer = path[stop - 1]
    ret = [ticket(b, payer, caller) for b in (actual, replacement)]
    assert ret[0] == ret[1] == list(legs[stop - 1][0])
    clocks = [
        [int(b.credit[caller]), int(versions(b)[caller])] for b in (actual, replacement)
    ]
    assert clocks[0][0] == clocks[1][0] == legs[stop - 1][2][2]
    payer_clocks = [
        [int(b.credit[payer]), int(versions(b)[payer])] for b in (actual, replacement)
    ]
    return actual, {
        "omitted": list(legs[start][0]),
        "firstPayee": first,
        "commonFollowingPayments": stop - start - 1,
        "beforeCredit": int(parent.credit[caller]),
        "returnTicket": ret[0],
        "returnCreditVersion": clocks,
        "returnPayerCreditVersion": payer_clocks,
        "allWorkingJournalsCompared": len(active),
        "changedHomeAndLengths": changed,
        "unfundedTaskAttemptsAtOtherHomes": len(active) - 1,
        "blankAppendedWords": 0,
        "firstTaskPrices": readings,
    }


def run():
    opening = science["prepare"](202, seed=1503, stock=4, reverse_priority=True)
    cold = science["Settlement"](opening).advance()
    source = science["settle"](
        cold, science["grants"](11, science["PAIRS"], "location")
    )
    bank = reserve(source, {47: 64})
    flights = books["load"](FLIGHTS / "held-books.json.gz")["1503/11"]["flights"]
    reader = books["Reader"](books["site_books"](1503, 11))
    for flight in flights[:35]:
        before = versions(bank)
        admit(bank, [47])
        assert since(bank, before) == flight
        reader.read(flight, 47)
    path, legs = reader.read(flights[35], 47)
    before = versions(bank)
    admit(bank, [47], limit=0)
    pay(bank, path[:1909])
    assert [path[i] for i in (1909, 1910, 2106, 2107, 2108, 2176, 2182, 2583)] == [
        0,
        3,
        47,
        26,
        13,
        13,
        47,
        0,
    ]
    checks = {
        1909: [(0, 0, 0), (3, 1, 0)],
        1910: [(0, 1, 0), (3, 0, 0)],
        2105: [(47, 1, 1)],
        2106: [(47, 0, 0)],
        2107: [(13, 1, 1)],
        2108: [(13, 0, 0)],
        2109: [(13, 1, 1)],
        2182: [(47, 0, 0)],
        2583: [(0, 0, 0), (3, 1, 1)],
    }
    original, outer = compare(bank, path, legs, 1909, 2583, checks)
    pay(original, path[2583:-1])
    assert since(original, before) == flights[35]
    pay(bank, path[1909:2106])
    inner_checks = {
        2106: [(47, 0, 0), (26, 1, 0)],
        2107: [(47, 1, 0), (26, 0, 0), (13, 1, 1)],
        2108: [(13, 0, 0)],
        2109: [(13, 1, 1)],
        2182: [(47, 0, 0)],
    }
    _, inner = compare(bank, path, legs, 2106, 2182, inner_checks)
    assert [r[2] for r in inner["firstTaskPrices"]["2182/47"]] == [70, 26]
    visits = [i for i in range(2107, 2182) if path[i] == 13]
    assert [legs[i - 1][2][2] for i in visits] == [1974, 1975, 1976]
    selected = [
        1909,
        1910,
        2106,
        2107,
        2108,
        2109,
        *visits[1:],
        2177,
        2178,
        2179,
        2180,
        2181,
        2182,
        2583,
    ]
    return {
        "source": "1503/11",
        "grant": 36,
        "recordsAtPayment": {str(i): legs[i - 1] for i in selected},
        "holdAt0": outer,
        "holdAt47": inner,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    output = (json.dumps(run(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    receipt = HERE / "readings.json"
    if args.record:
        receipt.write_bytes(output)
    assert receipt.read_bytes() == output
    print(
        "Grant 36 replayed. Both replacement returns and the bilateral price controls agree."
    )
