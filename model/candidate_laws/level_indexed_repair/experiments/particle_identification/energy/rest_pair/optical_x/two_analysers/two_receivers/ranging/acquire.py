"""Measure first echoes on X's local clock after a verified blank-plate optical catch."""

from collections import Counter
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "acquire.py"))
CATCH = ORIGINAL["CATCH"]
NATIVE = ORIGINAL["NATIVE"]
X, A, L, R = ORIGINAL["X"], 32676894, 32676876, 32676866
MOTORS = {X: A, L: 32670739, R: 32676871}
TURNS = 12


def sweep(bank):
    v = NATIVE["View"](*(getattr(bank, k).ctypes.data for k in NATIVE["FIELDS"]))
    if NATIVE["native"]().advance(
        ctypes.byref(v), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
    ):
        raise RuntimeError("Native clock sweep exceeded the reserve")


def retire(bank, i, amount=1):
    assert bank.stock[i] >= amount
    bank.stock[i] -= amount
    bank.stock[bank.a.sink] += amount


def prepare_left(catch, ids, names, enabled):
    b = NATIVE["fork"](catch)
    cut = b.credit + b.debit
    left = ids[L]
    assert b.stock[left] == 1 and not b.mask[left] and b.debit[left] == 0
    assert list(b.near[left]).index(ids[X]) == (b.hand[left] + 2) % 3
    assert b.near[ids[R], b.hand[ids[R]]] == ids[X]
    if enabled:
        ORIGINAL["grant"](b, [left, left])
        while b.debit[left] == 0:
            sweep(b)
        assert b.debit[left] == 2 and b.near[left, b.hand[left]] == ids[X]
        for word in b.words(left)[cut[left] :]:
            retire(b, b.near[left, int(word) % 8])
        CATCH["service"](b, ids, [])
    return b, CATCH["delta"](b, cut, names)


def modes():
    for priority in ("native", "first", "last"):
        for arm, wait in (
            ("prompt", 0),
            *((side, n) for side in ("left", "right") for n in (1, 2, 4)),
        ):
            yield priority, arm, wait
    yield "native", "uncommissioned", 0
    yield "native", "dark", 0


def shot(start, ids, names, priority, arm, wait):
    b = NATIVE["fork"](start)
    station = {"left": L, "right": R}.get(arm)
    if priority != "native":
        h, clock = ids[X], ids[A]
        roster = b.priority.copy()
        others = [v for v in roster[h] if v != clock]
        roster[h] = [clock, *others] if priority == "first" else [*others, clock]
        b.priority = roster
        b.a = replace(b.a, priority=roster)
    cut = b.credit + b.debit
    payers = [*MOTORS.values(), X, L, R]
    assert len(set(payers)) == len(payers)
    for who, motor in MOTORS.items():
        assert ids[who] in b.near[ids[motor]]
        assert set(b.near[ids[motor]]).isdisjoint(ids[v] for v in MOTORS.values())
        assert b.stock[ids[motor]] in (0, 1)
    funding = {
        motor: 3 * TURNS + 1 - int(b.stock[ids[motor]]) for motor in MOTORS.values()
    }
    for u, amount in funding.items():
        b.stock[ids[u]] += amount
    b.progress[1] = 0
    spent = Counter()
    issued = False
    actions = []
    responders = set()
    first_date = None
    released = False

    def log(u):
        return b.words(ids[u])[cut[ids[u]] :]

    def ticks(u):
        addr = 3 + list(b.priority[ids[u]]).index(ids[MOTORS[u]])
        return sum(int(w) % 8 == addr for w in log(u))

    for _ in range(48):
        prior = {u: int(b.debit[ids[u]]) for u in payers}
        booked = {u: int(b.credit[ids[u]] + prior[u]) for u in payers}
        sweep(b)
        for u in payers:
            uid = ids[u]
            if b.debit[uid] == prior[u]:
                continue
            for raw in b.words(uid)[booked[u] :]:
                code = int(raw) % 8
                if code >= 3:
                    continue
                target = int(b.near[uid, code])
                v = names[target]
                if u in MOTORS.values() or (u == X and v == A) or u in (L, R):
                    retire(b, target)
                    spent[u, v] += 1
                if u in (L, R):
                    assert u not in responders
                    responders.add(u)
                if u == X and v == station:
                    assert first_date is None
                    retire(b, target)
                    own = log(v).tolist()
                    clock_slot = 3 + list(b.priority[target]).index(ids[MOTORS[v]])
                    science = 3 + list(b.priority[target]).index(uid)
                    before = next(k for k, w in enumerate(own) if w % 8 == science)
                    first_date = sum(w % 8 == clock_slot for w in own[:before])
                    actions.append(["hold", v, len(own), ticks(v)])
        if arm != "dark" and not issued and ticks(X) == 1:
            ORIGINAL["grant"](b, [ids[X]] * 3)
            actions.append(["launch", X, len(log(X)), ticks(X)])
            issued = True
        if (
            first_date is not None
            and not released
            and ticks(station) >= first_date + wait
        ):
            assert b.stock[b.a.sink] > 0
            b.stock[b.a.sink] -= 1
            b.stock[ids[station]] += 1
            b.progress[1] = 0
            actions.append(["release", station, len(log(station)), ticks(station)])
            released = True
        if responders == {L, R} or (arm == "dark" and ticks(X) == 8):
            break
    else:
        raise RuntimeError("Missing expected reply or clock expiry")
    assert issued == (arm != "dark") and released == (station is not None)
    assert b.stock.min() >= 0
    assert (
        int(b.stock.sum())
        == int(start.stock.sum()) + sum(funding.values()) + 3 * issued
    )
    return dict(
        pages=CATCH["delta"](b, cut, names),
        actions=actions,
        funding=funding,
        retired=[[*edge, n] for edge, n in sorted(spent.items())],
    )


def campaign(width, sense):
    caught, ids, names = CATCH["caught"](width, sense, 1, 0, 0)
    work = CATCH["meter"](NATIVE["fork"](caught), ids, names, (1, 1))
    assert work == CATCH["reference_books"]()[f"{sense}/1"]["rows"]["0/0"]["work"]
    ready, paid = prepare_left(caught, ids, names, True)
    runs = {
        f"{p}/{side}/{n}": shot(
            caught if side == "uncommissioned" else ready, ids, names, p, side, n
        )
        for p, side, n in modes()
    }
    roster = set(paid)
    for run in runs.values():
        roster.update(run["pages"])
    chart = {
        u: [
            [names.get(int(v)) for v in arr[ids[int(u)]]]
            for arr in (caught.near, caught.priority)
        ]
        for u in sorted(roster)
    }
    return dict(work=work, commission=paid, runs=runs, chart=chart)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = {}
    for sense in (-1, 1):
        small, wide = campaign(3, sense), campaign(4, sense)
        assert all(small[k] == wide[k] for k in ("work", "commission", "runs"))
        data[str(sense)] = wide
        print(
            f"Both physical collars match the measured priority, sense {sense}.",
            flush=True,
        )
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
