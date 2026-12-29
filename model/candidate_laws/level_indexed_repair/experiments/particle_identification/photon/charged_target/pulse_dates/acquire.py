"""Acquire post-train target pages and work prices on the Level 202 charged-target opening."""

import argparse
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "mark_acquire.py"))
LAB, READ = RIG["LAB"], RIG["READ"]
A, B, T, W = LAB["A"], LAB["B"], LAB["T"], RIG["CLOSE"]
H, PARK = 32676894, 32676874
TRAINS = {
    "two": (0, 2, 4, 6),
    "three": (0, 3, 6, 9),
    "four": (0, 4, 8, 12),
    "irregular": (0, 1, 5, 10),
    "dark": (),
    "endowment": (),
}
NEAR = LAB["peers"]


@cache
def opening(width, origin, witness_mark):
    mesh, ids = LAB["setup"](width, 1, -1, "flight", A)
    hand = mesh.hand.copy()
    for u, v in ((A, T), (B, T), (H, B), (T, W)):
        hand[ids[u]] = NEAR(u).index(v)
    mask = mesh.mask.copy()
    assert not mask.any()
    for u, label in ((T, 1), (H, 2), (W, witness_mark)):
        mask[ids[u]] = label
    s = mesh.stock.copy()
    if origin != "quiet":
        s[ids[1940 if origin == "flight" else A]] += 1
    bank = LAB["SP"]["Settlement"](replace(mesh, hand=hand, mask=mask, stock=s))
    if origin == "flight":
        original = RIG["ARCHIVE"][str(A)]["trials"]["1/-1/flight"]["science"]
        path = READ["path_of"](original, 1940)
        assert path[-3:] == [A, T, W] and not {B, H, W, T}.intersection(path[:-2])
        bank.advance(limit=len(path) - 2)
        science = LAB["book"](bank)
        assert READ["path_of"](science, 1940) == path[:-1]
        for u, words in science.items():
            ref = bytes.fromhex(original[str(u)])
            assert bytes.fromhex(words) == (ref[:-1] if u == T else ref)
    elif origin == "local":
        bank.advance(limit=2)
        assert READ["path_of"](LAB["book"](bank), A) == [A, T]
    assert bank.credit[ids[T]] == int(origin != "quiet") and not bank.debit[ids[T]]
    assert not bank.credit[ids[W]] and not bank.page[ids[T]].any()
    return bank, ids


def trial(width, name, origin, tag_at, witness_mark):
    initial, ids = opening(width, origin, witness_mark)
    pulses = TRAINS[name]
    # Four science units reach T in each train or its endowment control.
    # Nine units allow A to buy the remaining three full turns after the first flight.
    added = {ids[B]: 39, ids[H]: 1}
    if pulses:
        added[ids[A]] = 9
    else:
        added[ids[PARK]] = 6 if name == "endowment" else 10
        if name == "endowment":
            added[ids[T]] = 4
    bank = LAB["reserve"](initial, added)
    LAB["admit"](bank, added, limit=0)
    active = {A, B, H, T, W, PARK}
    for u in (A, B, H, T):
        active.update(NEAR(u))
    reverse = {ids[u]: u for u in active}
    before = {u: int(initial.debit[ids[u]] + initial.credit[ids[u]]) for u in active}
    baseline = {
        u: [
            int(initial.stock[ids[u]]),
            int(initial.hand[ids[u]]),
            int(initial.mask[ids[u]]),
            int(initial.credit[ids[u]]),
        ]
        for u in active
    }

    def issue(u, n=1):
        for _ in range(n):
            assert LAB["ATTEMPT"](bank, ids[u])

    for tick in range(1, 14):
        if tick == tag_at:
            issue(H)
        issue(B, 3)
        if tick in pulses:
            issue(A, 3)
    assert not bank.credit[ids[W]] and not bank.debit[ids[T]]
    issue(T)
    assert bank.credit[ids[W]] == 1

    def page(u):
        raw = int(bank.page[ids[u], 0])
        stamp, author = divmod(raw, 1 << 32)
        return [reverse[author - 1], stamp] if raw else None

    report = {"target": page(T), "witness": page(W), "word": int(bank.words(ids[W])[0])}
    paid = 0
    while LAB["ATTEMPT"](bank, ids[T]):
        paid += 1
        assert paid <= 20
    assert not LAB["ATTEMPT"](bank, ids[T])
    books = {u: bank.words(ids[u])[before[u] :].tobytes().hex() for u in active}
    assert sum(len(bytes.fromhex(b)) for b in books.values()) == int(
        bank.debit.sum()
        + bank.credit.sum()
        - initial.debit.sum()
        - initial.credit.sum()
    )
    return {
        "initial": baseline,
        "funds": {reverse[i]: n for i, n in added.items()},
        "words": books,
        "report": report,
        "paidAfterReport": paid,
        "refused": True,
    }


def acquire(width):
    rows = {}
    for name, pulses in TRAINS.items():
        for origin in ("local", "flight") if pulses else ("quiet",):
            keys = range(1, 14) if origin == "local" else (6, 8)
            for k in keys:
                for mark in (
                    (4, 0) if origin == "local" and name == "three" and k == 8 else (4,)
                ):
                    rows[f"{name}/{origin}/{k}/{mark}"] = trial(
                        width, name, origin, k, mark
                    )
    return rows


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    make = cli.parse_args().record
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "receipts.json.gz"
    if make and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        f"{len(data)} stored trains, controls and paid witnesses reproduced on both collars."
    )
