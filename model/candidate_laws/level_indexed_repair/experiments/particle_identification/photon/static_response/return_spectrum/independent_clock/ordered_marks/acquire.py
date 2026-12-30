"""Date the three same-side issues of one surplus, then price its return to the motor."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
API, SMALL, STATIC = (LAB[k] for k in ("API", "SMALL", "STATIC"))
NATIVE = API["S"]
READ = run_path(str(HERE / "read.py"))


def words(bank, loc):
    return {
        str(i): bank.words(u).tobytes().hex()
        for i, u in enumerate(loc)
        if bank.debit[u] + bank.credit[u]
    }


def exposure(cold, loc, delay, parked):
    s, h = loc[0], loc[6]
    taps = [loc[i] for i in (0, 12, 13)]
    assert set(taps) == set(cold.a.near[h])
    bank = NATIVE.reserve(cold, [h] * 46 + ([s] if delay else []))
    NATIVE.advance_reserved(bank, [h] * 45, limit=0)
    turns = 0
    withdrawals = []
    caught = False
    while turns < 15:
        issued, received = int(bank.debit[h]), int(bank.credit[h])
        bank.advance(limit=1)
        sent = int(bank.debit[h]) - issued
        if sent:
            assert sent == 3
            turns += 1
            for v in taps:
                assert bank.stock[v] >= 1
                bank.stock[v] -= 1
                bank.stock[bank.a.sink] += 1
            if turns == delay:
                NATIVE.advance_reserved(bank, [s], limit=0)
        if bank.credit[h] > received:
            assert not caught and bank.debit[s] == 3 and bank.credit[h] == 1
            caught = True
            if parked:
                assert bank.stock[h] >= 2
                withdrawals.append([int(bank.credit[h]), int(bank.debit[h])])
                bank.stock[h] -= 1
                bank.stock[bank.a.sink] += 1
    assert caught == bool(delay) and bank.stock[h] == 1 + int(caught and not parked)
    books = words(bank, loc)
    bids = []
    for amount in (0, 1):
        child = NATIVE.reserve(bank, [])
        NATIVE.advance_reserved(child, [h] * amount, limit=0)
        before = int(child.credit[s])
        for _ in range(2):
            child.advance(limit=1)
            if child.credit[s] != before:
                break
        bids.append(
            {
                k: tape[len(books.get(k, "")) :]
                for k, tape in words(child, loc).items()
                if tape != books.get(k, "")
            }
        )
    return dict(books=books, withdrawals=withdrawals, bids=bids)


def capture(level):
    name = "books.json.gz" if level == 202 else "small.json.gz"
    source = json.loads(gzip.decompress((STATIC / name).read_bytes()))
    paths = READ["paths"](name)
    pairs = READ["enrol"](paths)
    settings = {(85, 2), (85, 0)}
    for first, second, lag in pairs:
        settings.update(((first, 1), (second, 1 + lag)))
    if level == 202:
        mesh, ids, _ = API["LAB"]["apparatus"](4)
    else:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        ids = {u: u for u in source["sites"]}
    loc = [ids[u] for u in source["sites"]]
    stock = np.zeros_like(mesh.stock)
    stock[loc[:12]] = 1
    hands = np.zeros_like(mesh.hand)
    hands[loc[:12]] = source["initial"]
    hand_h = list(mesh.near[loc[6]]).index(loc[0])
    result = {}
    for j, original in enumerate(source["groups"]["far/0"]):
        delays = sorted(lag for i, lag in settings if i == j)
        for reverse in (False, True) if delays else ():
            hand = hands.copy()
            hand[loc[6]] = hand_h
            priority = mesh.priority.copy()
            if reverse:
                priority[loc[0]] = priority[loc[0], ::-1]
            cold = NATIVE.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=priority)
            ).advance()
            for delay in delays:
                for parked in (False, True) if delay else (False,):
                    result[f"{j}/{delay}/{int(reverse)}/{int(parked)}"] = exposure(
                        cold, loc, delay, parked
                    )
        for i, tape in original.items():
            u = loc[int(i)]
            hands[u] = (int(hands[u]) + sum(w < 3 for w in bytes.fromhex(tape))) % 3
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = {str(level): capture(level) for level in (1, 202)}
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(sum(map(len, result.values())), "native exposures on both mountings")
