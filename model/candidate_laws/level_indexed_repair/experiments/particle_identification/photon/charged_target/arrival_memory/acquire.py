"""Independent native grants put the same optical pulse before, after or beside a pilot."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
OLD = run_path(str(HERE.parent / "read.py"))
A, B, T = LAB["A"], LAB["B"], LAB["T"]
W, MARK, CLOSE = 32676887, 2038, 32676882
PAIRS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
HELD = OLD["load"](HERE.parent / "held.json.gz")[str(A)]["trials"]


@cache
def apparatus(width, miss=False):
    return LAB["setup"](width, 1, -1, "miss" if miss else "flight", A)


def run(width, mode, order, flip=False):
    mesh, ids = apparatus(width, mode == "shutter")
    names = {i: u for u, i in ids.items()}
    stock, mask, priority = mesh.stock.copy(), mesh.mask.copy(), mesh.priority.copy()
    assert not mask.any()
    assert all(stock[ids[u]] == 1 for u in (MARK, A, B, T, W))
    assert OLD["neighbours"](T)[mesh.hand[ids[T]]] == W
    assert OLD["neighbours"](B)[mesh.hand[ids[B]]] == T
    stock[ids[T]] = stock[ids[W]] = 0
    marks = {T: 2, B: 4, W: 8}
    if mode == "direct":
        marks[A] = 1
    elif mode == "preset":
        marks[T] = 7
    elif mode != "unmarked":
        marks[MARK] = 1
    for u, bits in marks.items():
        mask[ids[u]] = bits
    if flip:
        assert all(x >= 0 for x in priority[ids[T]])
        priority[ids[T]] = priority[ids[T]][::-1]
    hand = mesh.hand.copy()
    hand[ids[CLOSE]] = OLD["neighbours"](CLOSE).index(W)
    mesh = replace(mesh, stock=stock, hand=hand, mask=mask, priority=priority)
    start = {"direct": A, "relay": MARK}.get(mode, 1940)
    dark, preset = mode == "dark", mode == "preset"
    funds = [T, T] if preset else [B] + ([] if dark else [start])
    cold = LAB["SP"]["Settlement"](mesh).advance()
    bank = LAB["reserve"](cold, [ids[u] for u in funds])

    def credit(u):
        return int(bank.credit[ids[u]])

    admissions = []

    def give(sites):
        admissions.append([list(sites), [credit(u) for u in (A, B, T, W)]])
        LAB["admit"](bank, [ids[u] for u in sites], limit=0)

    if preset:
        give([T, T])
        bank.advance()
    elif dark:
        give([B])
        bank.advance()
    elif order == "together":
        # Admit B only after A actually hears the source on the original chain.
        give([start])
        path = OLD["path_of"](HELD["1/-1/flight"]["science"], 1940)
        bank.advance(limit=path.index(A) + start % 2)
        assert (
            credit(A) == 1 and credit(T) == credit(W) == 0 and bank.debit[ids[A]] == 0
        )
        give([B])
        bank.advance()
    else:
        for u in [start, B] if order == "science-first" else [B, start]:
            give([u])
            bank.advance()
    assert bank.settled and not bank.remaining

    def station(u):
        i = ids[u]
        pages = []
        for code, raw in zip(PAIRS, bank.page[i], strict=True):
            if raw:
                c, j = divmod(int(raw), 1 << 32)
                pages.append([code, names[j - 1], c])
        return dict(
            credit=credit(u),
            mask=int(bank.mask[i]),
            stock=int(bank.stock[i]),
            pages=pages,
        )

    before_close = station(W)
    at = bank.debit + bank.credit
    closed = LAB["reserve"](bank, [ids[CLOSE]])
    LAB["admit"](closed, [ids[CLOSE]], limit=0)
    while closed.credit[ids[W]] == before_close["credit"] and not closed.settled:
        closed.advance(limit=1)
    end = closed.debit + closed.credit
    changed = {
        names[j]: closed.words(j)[at[j] :].tobytes().hex()
        for j in LAB["np"].flatnonzero(end - at)
    }
    assert set(changed) == {CLOSE, W}
    words = LAB["book"](bank)
    # Every book has its address in the pre-existing scientific route or
    # the pilot connection. Encode long books by that archived address order.
    path = OLD["path_of"](HELD["1/-1/flight"]["science"], 1940)
    roster = list(dict.fromkeys([*path, B]))
    assert set(words) <= set(roster) and roster.count(T) == roster.count(W) == 1
    target = station(T)
    bank = closed
    return dict(
        close=dict(words=changed, witness=station(W)),
        admissions=admissions,
        marks=marks,
        target_in=[names[int(v)] for v in priority[ids[T]]],
        words=[words.get(u, "") for u in roster],
        target=target,
        witness=before_close,
    )


def acquire(width):
    out = {}
    for mode in ("optical", "unmarked", "relay", "direct", "shutter"):
        for order in ("science-first", "pilot-first"):
            out[f"{mode}/{order}"] = run(width, mode, order)
    for mode in ("dark", "preset"):
        out[mode] = run(width, mode, "")
    for flip in (False, True):
        out[f"optical/together/{int(flip)}"] = run(
            width, "optical", "together", flip=flip
        )
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "receipts.json.gz"
    if sys.argv[1:]:
        with out.open("wb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "All",
        len(data),
        "optical target preparations, including both ordinary intake orders, agree on physical collars two and three.",
    )
