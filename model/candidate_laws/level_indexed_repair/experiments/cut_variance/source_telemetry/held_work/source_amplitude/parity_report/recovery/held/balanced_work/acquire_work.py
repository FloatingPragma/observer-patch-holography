"""Compensate every source, then let a reported first-batch fact fund a timed task."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire_code import (  # noqa: E402
    LEAVES,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
    source_bit,
)
from acquire import switches  # noqa: E402

PATHS = (
    (0, 3, 8, 19, 6, 17, 28, 15, 30),
    (2, 1, 4, 15, 30),
    (4, 15, 30),
    (6, 17, 28, 15, 30),
)


def turn(bank, h):
    pay(bank, array("i", [h]) * 3)


def sponsor(bank, caller, receiver):
    return min(int(v) for v in bank.near[receiver] if v != caller and v != bank.a.sink)


def heard(bank, receiver, start):
    slots = (bank.words(receiver)[start:] & 7).tolist()
    assert len(slots) == 2 and all(op >= 3 for op in slots)
    return [int(bank.priority[receiver, op - 3]) for op in slots]


def mount(parent, mode):
    budget = Counter({30: 3, 76: 3})
    for path in PATHS:
        for h, v in zip(path, path[1:]):
            budget[h] += 3
            budget[sponsor(parent, h, v)] += 3
            budget[v] += 1
    bank = reserve(parent, budget)
    start = checkpoint(bank)
    markers = {}
    for h in LEAVES:
        (markers[h],) = [
            version
            for (home, version), ns in parent.funding_log.items()
            if home == h and 2 in ns
        ]
    decoded = []
    windows = []
    for path in PATHS:
        first = path[0]
        value = 0 if mode == "blind" else source_bit(bank, first, markers[first])
        for h, v in zip(path, path[1:]):
            w = sponsor(bank, h, v)
            cut = int(bank.credit[v] + bank.debit[v])
            advance_reserved(bank, {h: 3, w: 3, v: 1}, limit=0)
            # Fixed permissions: h in the first or last slot, w in the middle.
            if value:
                turn(bank, h)
            turn(bank, w)
            if not value:
                turn(bank, h)
            observed = heard(bank, v, cut)
            assert sorted(observed) == sorted((h, w))
            value = int(observed[0] == h)
            windows.append((h, w, v, cut))
        decoded.append(value)

    between = checkpoint(bank)
    link = since(bank, start)
    assert bank.stock[51] == 1 and 51 not in budget
    grant = {30: 3, 76: 3}
    advance_reserved(bank, grant, limit=0)
    early = sum(decoded) % 2 == 0
    if mode == "reverse":
        early = not early
    if early:
        turn(bank, 30)
    # The catcher can spend before the independent marker only with a surplus.
    initial_debit = int(bank.debit[51])
    if bank.stock[51] > 1:
        pay(bank, array("i", [51]))
    turn(bank, 76)
    if not early:
        turn(bank, 30)
    if bank.debit[51] == initial_debit:
        pay(bank, array("i", [51]))
    assert bank.debit[51] == initial_debit + 1
    assert not bank.remaining and int(bank.stock.sum() - parent.stock.sum()) == sum(
        budget.values()
    )
    return dict(
        relay=link,
        windows=windows,
        deadline=since(bank, between),
        grants=sum(budget.values()),
    ), bank


def complete_panel(parent):
    # 30 reads its own four one-unit marks delimiting the final hops from 15.
    cuts = sorted(
        version
        for (h, version), amounts in parent.funding_log.items()
        if h == 30 and 1 in amounts
    )
    assert len(cuts) == 4
    bits = []
    for cut in cuts:
        slots = parent.words(30)[cut : cut + 2] & 7
        payers = [int(parent.priority[30, s - 3]) for s in slots]
        assert sorted(payers) == [15, 47]
        bits.append(int(payers[0] == 15))
    x, y = bits[2] + bits[3], bits[0] + bits[1]
    bank = reserve(parent, {72: 12, 30: 9, 76: 9})
    start = checkpoint(bank)
    advance_reserved(bank, {72: 3}, limit=0)
    turn(bank, 72)
    pay(bank, array("i", [51, 51]))
    assert bank.stock[51] == 1
    reset = since(bank, start)
    windows = []
    for corner in ((0, 0), (0, 2), (2, 0)):
        start = checkpoint(bank)
        advance_reserved(bank, {30: 3, 76: 3, 72: 3}, limit=0)
        before = int(bank.debit[51])
        early = (x, y) == corner
        if early:
            turn(bank, 30)
        if bank.stock[51] > 1:
            pay(bank, array("i", [51]))
        turn(bank, 76)
        if not early:
            turn(bank, 30)
        if bank.debit[51] == before:
            pay(bank, array("i", [51]))
        turn(bank, 72)
        pay(bank, array("i", [51, 51]))
        assert bank.stock[51] == 1 and bank.debit[51] == before + 3
        windows.append(since(bank, start))
    assert not bank.remaining
    return dict(reset=reset, windows=windows), bank


def run():
    held = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    pairs = switches(cold)
    result = {}
    groups = []
    for mask in range(16):
        first = settle(cold, grants(mask, pairs, "location"))
        assert (
            since(first, checkpoint(cold))
            == held["modes"]["location"]["runs"][str(mask)]["words"]
        )
        other = grants(15 - mask, pairs, "location")
        marks = {h: 2 for h in LEAVES}
        bank = reserve(first, Counter(other) + Counter(marks))
        advance_reserved(bank, marks, limit=0)
        advance_reserved(bank, other)
        assert bank.settled
        # Compare fields read by future native services. Historical transcripts
        # and propagated semantic stamps may carry different information.
        fields = (
            "stock",
            "hand",
            "sent",
            "credit",
            "debit",
            "mask",
            "page",
            "offer",
            "ack",
            "known",
            "direct",
            "first",
        )
        if mask == 0:
            baseline = {k: getattr(bank, k).copy() for k in fields}
        changes = {k: int((getattr(bank, k) != baseline[k]).sum()) for k in fields}
        assert all(count == 0 for field, count in changes.items() if field != "known")
        if bank.known.tobytes() not in groups:
            groups.append(bank.known.tobytes())
        trials = {}
        probe = settle(bank, [30])
        for mode in ("true", "blind", "reverse"):
            trials[mode], end = mount(bank, mode)
            if mode == "true":
                panel, finish = complete_panel(end)
                if mask == 0:
                    final_panel = {
                        k: getattr(finish, k).copy()
                        for k in ("stock", "hand", "sent", "credit", "debit")
                    }
                assert all(
                    (getattr(finish, k) == value).all()
                    for k, value in final_panel.items()
                )
            if mask == 0 and mode == "true":
                final = {
                    k: getattr(end, k).copy()
                    for k in ("stock", "hand", "sent", "credit", "debit")
                }
            assert all((getattr(end, k) == value).all() for k, value in final.items())
        result[str(mask)] = dict(
            second=since(bank, checkpoint(first)),
            differences=changes,
            lane=int(bank.progress[0] % 2),
            probe=since(probe, checkpoint(bank)),
            trials=trials,
            panel=panel,
            nativeMarks={
                str(h): bank.front[
                    side, int(cold.credit[h]) : int(bank.credit[h])
                ].tolist()
                for side, h in enumerate((0, bank.a.bea))
            },
            retainedClass=groups.index(bank.known.tobytes()),
        )
    result["initialStamps"] = cold.known[: cold.a.sink].tolist()
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    flags = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if flags.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "16 complementary clearings, 16 passive probes and 48 constant-traffic work assays verified."
    )
