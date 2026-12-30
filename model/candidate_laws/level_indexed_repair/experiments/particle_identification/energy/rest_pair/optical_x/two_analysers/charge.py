"""Predict the signed work meter from the eight settled worker cuts.

The footprint protocol of converted_pair/outlet_flux.py mounts only the eight
workers, leaves every exterior observer receiving, and warms each worker with
four grants. In service.c, mounted() chooses a payment from stock, hand and
fixed contacts alone. The low three bits of the two local words are its
outgoing door and incoming slot. Labels cannot block an admissible payment:
a nonempty provenance entry for a pair implies both labels already belong to
the holder's mask, initially vacuously. take() unions the payer's mask before
copying its pages, and writes a new origin only for the exact *new* pair.
Such a creation cannot collide with a previous origin. With the usual
reserved journal capacity, induction gives the same low words, prices and
counts for every reachable labeling of a fixed stock/hand cut.
"""

from fractions import Fraction
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = HERE.parents[3] / "photon/charged_target/converted_pair"
METER = run_path(str(OPT / "opened_x_read.py"))
C, N, T, M, Z, D, W, X = (METER[k] for k in ("C", "N", "T", "M", "Z", "D", "W", "X"))
WORKERS = (C, N, T, M, Z, D, W, X)  # Exact mounting order in opened_x.py.
OUT = tuple(sorted(METER["OUT"]))
DOSE, GROUPS, REF = (METER[k] for k in ("DOSE", "GROUPS", "REF"))
NEAR = {u: METER["peers"](u) for u in WORKERS}
SLOTS = {u: tuple(METER["SLOT"](u, v) for v in NEAR[u]) for u in WORKERS}


def priced(cut):
    """At a settled worker a grant or two buys one witnessed issue on a copy."""
    return {str(u): [[], 2 - stock, [door, SLOTS[u][door]]]
            for u, (stock, door) in zip(WORKERS, cut, strict=True)}


def clear(cut, grants):
    """Execute the original nested worker sweep, retaining every local low word."""
    stock = {u: n + grants.get(u, 0) for u, (n, _) in zip(WORKERS, cut, strict=True)}
    hands = {u: k for u, (_, k) in zip(WORKERS, cut, strict=True)}
    words = {u: bytearray() for u in (*WORKERS, *OUT)}
    while any(n > 1 for n in stock.values()):
        for u in WORKERS:
            while stock[u] > 1:
                k = hands[u]
                v = NEAR[u][k]
                stock[u] -= 1
                hands[u] = (k + 1) % 3
                words[u].append(k)
                words[v].append(SLOTS[u][k])
                if v in stock:
                    stock[v] += 1
    final = tuple((stock[u], hands[u]) for u in WORKERS)
    return final, words


@cache
def original():
    """Cross-check the projected engine against actual native laboratory pages."""
    settings = METER["load"](OPT / "opened_x.json.gz")["settings"]
    h = METER["calibrate"](settings)
    for name, row in settings.items():
        _, source = name.split("/")
        if not source.isnumeric():
            continue
        dose_site = int(source)
        opened = METER["PRICED"](row["opening"], WORKERS)
        cut = tuple(opened[u] for u in WORKERS)
        final, words = clear(cut, {dose_site: DOSE})
        assert priced(final) == row["final"]
        assert all(words[u].hex() == row["internal"][str(u)] for u in WORKERS)
        assert all(words[u].hex() == row["exits"][str(u)] for u in OUT)
    return h


@cache
def measurement(cut):
    h = original()
    assert all(n in (0, 1) and k in range(3) for n, k in cut)
    opened, _ = clear(cut, dict.fromkeys(WORKERS, 4))
    assert all(n == 1 for n, _ in opened)
    prices = priced(opened)
    assert METER["PRICED"](prices, WORKERS) == dict(zip(WORKERS, opened, strict=True))
    totals = {}
    for u in (*REF, D, X):
        final, words = clear(opened, {u: DOSE})
        assert final == opened and priced(final) == prices
        assert sum(len(words[v]) for v in OUT) == DOSE
        totals[u] = [sum(len(words[v]) for v in group) for group in GROUPS]
        left, right = GROUPS[-1]
        assert len(words[left]) == len(words[right])
    gains, determinant = METER["BASE"]["solve"](
        [totals[u] for u in REF], [DOSE * value for value in REF.values()]
    )
    assert determinant and gains == [3, 3, -3, -4]
    for u in (*REF, D, X):
        inferred = sum(a * b for a, b in zip(gains, totals[u], strict=True)) / DOSE
        assert inferred == h[u]
    assert totals[D] == [9, 63, 18, 246] and totals[X] == [3, 21, 6, 630]
    # In the held cut the ready door is the same as that of a vacant X copy.
    # Evaluate the signed difference with the meter's complete door correction.
    stock, door = cut[WORKERS.index(X)]
    assert stock == 1
    value = METER["BASE"]["value"]
    change = value(X, (stock, door), h) - value(X, (0, door), h)
    assert change == Fraction(-3)
    return change


def check(meter_start):
    """Read a campaign's stock/door snapshot and return X relative to vacant X."""
    state = {int(u): tuple(row) for u, row in meter_start.items()}
    return measurement(tuple(state[u] for u in WORKERS))


def check_native(parent, ids):
    """Optional native spot-check on a live colored cut, retaining all prior pages."""
    import ctypes
    from copy import copy
    import numpy as np

    native = run_path(str(HERE.parent / "common_radar/acquire.py"))
    local = tuple(ids[u] for u in WORKERS)

    def shoot(start, funds):
        cut = tuple((int(start.stock[i]), int(start.hand[i])) for i in local)
        final, expected = clear(cut, funds)
        bank = copy(start)
        for field in native["FIELDS"]:
            if field not in ("near", "priority", "start", "tape"):
                setattr(bank, field, getattr(start, field).copy())
        used = bank.credit + bank.debit
        lengths = used.copy()
        for u, words in expected.items():
            lengths[ids[u]] += len(words)
        bank.start = np.r_[np.int64(0), np.cumsum(lengths)]
        bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
        for i in np.flatnonzero(used):
            bank.tape[bank.start[i]:bank.start[i] + used[i]] = start.words(i)
        view = native["View"](*(getattr(bank, k).ctypes.data for k in native["FIELDS"]))

        def mounted(actions):
            batch = np.asarray(actions, dtype=np.int32)
            assert native["native"]().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                              bank.front.shape[1], batch.ctypes.data,
                                              len(batch)) == 0

        mounted([x for u, count in funds.items() for x in (-ids[u] - 1, count)])
        while any(bank.stock[i] > 1 for i in local):
            for i in local:
                if bank.stock[i] > 1:
                    mounted([i] * (int(bank.stock[i]) - 1))
        assert tuple((int(bank.stock[i]), int(bank.hand[i])) for i in local) == final
        colored = 0
        for u, words in expected.items():
            raw = bank.words(ids[u])[used[ids[u]]:]
            assert bytes(int(w) % 8 for w in raw) == words
            colored += int((raw >= 8).sum())
        return bank, colored

    ready, warm_colored = shoot(parent, dict.fromkeys(WORKERS, 4))
    columns = {u: shoot(ready, {u: DOSE})[1] for u in (*REF, D, X)}
    assert warm_colored and all(columns.values())
    assert check({u: (int(parent.stock[ids[u]]), int(parent.hand[ids[u]]))
                  for u in WORKERS}) == -3
    return warm_colored, columns


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    campaigns = METER["load"](HERE / "books.json.gz")
    assert all(check(row["meter_start"]) == -3 for row in campaigns.values())
    print("Four original standards give −3 at held X on every recorded campaign cut.")
