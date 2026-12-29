"""Price separating one of two caught units and returning it on the original source 389."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "work_balance/acquire.py"))
BASE = PREP["BASE"]
reserve, attempt, funding = (BASE[k] for k in ("reserve", "attempt", "funding"))
mark, words = PREP["mark"], PREP["words"]
CHAIN = (389, 390, 387, 420)
DONORS = (138, 412)


class Meter:
    def __init__(self, bank):
        self.bank = bank
        self.new()

    def new(self):
        self.actions = []
        self.cut = mark(self.bank)

    def report(self):
        out = dict(actions=self.actions, books=words(self.bank, self.cut))
        self.new()
        return out

    def fund(self, u):
        self.actions.append(["grant", *funding(self.bank, u)])

    def offer(self, u):
        stamp = int(self.bank.credit[u] + self.bank.debit[u])
        if not attempt(self.bank, u):
            self.actions.append(["refused", u, stamp])
            return None
        d = int(self.bank.words(u)[-1])
        assert 0 <= d < 3
        v = int(self.bank.a.near[u, d])
        assert v != self.bank.a.sink
        self.actions.append(["paid", u, v, d, int(self.bank.words(v)[-1])])
        return v

    def buy(self, u):
        v = self.offer(u)
        if v is None:
            self.fund(u)
            v = self.offer(u)
        assert v is not None
        return v


def assay(bank, homes):
    m = Meter(reserve(bank, {u: 3 for u in homes}))
    for u in homes:
        assert len({m.buy(u) for _ in range(3)}) == 3
    return m.report()


def stock_read(bank, C, B):
    return {u: assay(bank, [u]) for u in (C, B)}


def walk(m, route):
    for u, v in zip(route, route[1:]):
        for _ in range(3):
            if m.buy(u) == v:
                break
        else:
            raise AssertionError("Missing path receiver")
    return m.report()


def close_leg(m, path, earlier, from_site, to_site):
    counts = Counter(a[1] for row in earlier for a in row["actions"] if a[0] == "paid")
    fees = Counter(a[1] for row in earlier for a in row["actions"] if a[0] == "grant")
    turns = {u: int(u != to_site) for u in path}
    for u in path:
        incoming = sum(turns.get(int(v), 0) for v in m.bank.a.near[u])
        due = (
            3 * turns[u] - incoming + int(u == to_site) - int(u == from_site) - fees[u]
        )
        assert due >= 0
        for _ in range(due):
            m.fund(u)
    while any(counts[u] < 3 * turns[u] for u in path):
        old = sum(counts.values())
        for u in path:
            if counts[u] < 3 * turns[u] and m.offer(u) is not None:
                counts[u] += 1
        assert sum(counts.values()) > old
    return m.report()


def restored_split(after_outbound, path, split, boundary, initial_stock, initial_hand):
    m = Meter(reserve(after_outbound, {u: 10 for u in path}))
    C, B = path[0], path[-1]
    close = close_leg(m, path, [split], C, B)
    target = initial_stock.copy()
    target[0] -= 1
    target[-1] += 1
    assert np.array_equal(m.bank.stock[list(path)], target)
    assert np.array_equal(m.bank.hand, initial_hand)
    panel = {u: assay(m.bank, [u]) for u in path}
    outside = assay(m.bank, boundary)
    # A measured loan from the first interior home lets the far endpoint
    # reach its return door with the available one-turn budget.
    support = None
    if len(path) > 2:
        support = walk(m, path[1:])
    back = walk(m, path[::-1])
    receipts = [back] if support is None else [support, back]
    finish = close_leg(m, path, receipts, B, C)
    assert np.array_equal(m.bank.stock[list(path)], initial_stock)
    assert np.array_equal(m.bank.hand, initial_hand)
    return dict(
        close=close,
        panel=panel,
        outside=outside,
        support=support,
        back=back,
        finish=finish,
        final={u: assay(m.bank, [u]) for u in path},
        final_outside=assay(m.bank, boundary),
    )


def trial(original, path, donors):
    C, B = path[0], path[-1]
    boundary = sorted(
        {int(v) for u in path for v in original.a.near[u] if v not in path}
    )
    assert all(not set(original.a.near[u]).intersection(boundary) for u in boundary)
    m = Meter(reserve(original, {u: 10 for u in set(path) | set(DONORS)}))
    for u in donors:
        assert len({m.buy(u) for _ in range(3)}) == 3
    prep = m.report()
    before = stock_read(m.bank, C, B)
    baseline = assay(m.bank, boundary)
    working_stock = m.bank.stock[list(path)].copy()
    starting_doors = m.bank.hand.copy()
    split = walk(m, path)
    restored = (
        restored_split(m.bank, path, split, boundary, working_stock, starting_doors)
        if len(donors) == 2
        else None
    )
    # A job here includes the declared amount left at C. Make up for
    # outbound payments from C to its other neighbours, including grants
    # that were already required to activate the opening toward 390.
    spills = sum(
        a[0] == "paid" and a[1] == C and a[2] != path[1] for a in split["actions"]
    )
    bids = sum(a[:2] == ["grant", C] for a in split["actions"])
    assert bids <= spills
    for _ in range(spills - bids):
        m.fund(C)
    retention = m.report()
    parked = stock_read(m.bank, C, B)
    outside_split = assay(m.bank, boundary)
    inward = walk(m, path[::-1])
    # Restore all cut doors while preserving the recovered working stock.
    done = Counter(
        v[1] for leg in (split, inward) for v in leg["actions"] if v[0] == "paid"
    )
    for u in path:
        assert 1 <= done[u] <= 3
        for _ in range(3 - done[u]):
            m.fund(u)
            assert m.offer(u) in boundary
    completion = m.report()
    assert np.array_equal(m.bank.hand, starting_doors)
    assert np.array_equal(m.bank.stock[list(path)], working_stock)
    after = stock_read(m.bank, C, B)
    outside = assay(m.bank, boundary)
    return dict(
        prep=prep,
        before=before,
        baseline=baseline,
        split=split,
        retention=retention,
        parked=parked,
        outside_split=outside_split,
        inward=inward,
        completion=completion,
        after=after,
        outside=outside,
        restored=restored,
    )


def acquire():
    banks, _ = PREP["openings"]()
    return {
        f"{arm}/{d}/{tag}": trial(bank, CHAIN[: d + 1], donors)
        for arm, bank in banks.items()
        for d in range(1, 4)
        for tag, donors in (("A", DONORS[:1]), ("B", DONORS[1:]), ("pair", DONORS))
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Both source settings and all eighteen separation-and-return trials reproduced."
    )
