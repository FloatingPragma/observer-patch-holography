"""Price three faces on gates specified by local receipts or issues at the optical catcher."""

from collections import defaultdict
from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIELD = run_path(str(HERE / "catch_field.py"))
OPEN = FIELD["OPEN"]
LAB, EXP, DRIVE, X, D, B, R, L = (
    OPEN[k] for k in ("LAB", "EXP", "DRIVE", "X", "D", "B", "R", "L")
)
FACES, ALL = FIELD["FACES"], FIELD["ALL"]
SPOKES = {frozenset((X, u)) for u in LAB["peers"](X)}
PERIMETER = {
    frozenset((v, f[(j + 1) % len(f)])) for f in FACES for j, v in enumerate(f)
} - SPOKES
assert len(PERIMETER) == 12 and len(SPOKES) == 3


def address(bank, k):
    assert 0 <= k < bank.a.sink
    return int(bank.a.names[k // 2]) * 2 + int(k % 2)


def monitor(bank, ids):
    # Match the m-th debit on each directed bond to the m-th receipt on
    # that same bond. Local issue and receipt clocks belong to their owners.
    outgoing, incoming = defaultdict(list), defaultdict(list)
    for u in ALL:
        idx = ids[u]
        debit = credit = 0
        for word in bank.words(idx):
            w = int(word)
            if 0 <= w < 3:
                debit += 1
                v = LAB["peers"](u)[w]
                if frozenset((u, v)) in PERIMETER | SPOKES:
                    assert address(bank, bank.near[idx, w]) == v
                    outgoing[u, v].append((w, debit))
            else:
                assert 3 <= w < 6
                credit += 1
                v = address(bank, bank.priority[idx, w - 3])
                if frozenset((u, v)) in PERIMETER | SPOKES:
                    incoming[v, u].append((w, credit))
        assert (credit, debit) == (bank.credit[idx], bank.debit[idx])
    assert set(outgoing) == set(incoming)
    perimeter, spoke = [], []
    for u, v in sorted(outgoing):
        book = spoke if frozenset((u, v)) in SPOKES else perimeter
        for (issue, debit), (receipt, credit) in zip(
            outgoing[u, v], incoming[u, v], strict=True
        ):
            book.append([u, v, issue, receipt, debit, credit])
    return perimeter, spoke


def cut(bank, ids, funded, owner, side, peer):
    i = ids[owner]
    if side == "received":
        date = int(bank.credit[i])
        word = int(bank.words(i)[-1])
        assert 3 <= word < 6 and address(bank, bank.priority[i, word - 3]) == peer
    elif side == "issued":
        date = int(bank.debit[i])
        word = int(bank.words(i)[-1])
        assert 0 <= word < 3 and LAB["peers"](owner)[word] == peer
    else:
        assert side == "opening" and not len(bank.words(i))
        date = 0
    perimeter, spoke = monitor(bank, ids)
    return dict(
        prices=FIELD["prices"](bank, ids, ALL),
        xClock=[int(bank.credit[ids[X]]), int(bank.debit[ids[X]])],
        grants=funded,
        perimeter=perimeter,
        spoke=spoke,
        stop=[owner, side, peer, date],
    )


def trial(width, turn, case):
    mesh, ids, starts = DRIVE["mount"](width, turn, case, "V-first")
    h = mesh.hand.copy()
    h[ids[D]] = LAB["peers"](D).index(X)
    h[ids[X]] = LAB["peers"](X).index(R)
    assert LAB["peers"](R)[h[ids[R]]] == X
    cold = LAB["SP"]["Settlement"](replace(mesh, hand=h)).advance()
    assert cold.settled and not LAB["book"](cold) and not cold.mask.any()
    source = starts[0]
    cuts = {"opening": cut(cold, ids, 0, source, "opening", None)}
    bank = LAB["reserve"](cold, [ids[source]])
    raw, path, _ = FIELD["PREV"]["reference"](turn, case)
    LAB["admit"](bank, [ids[source]], limit=len(raw) // 4 + source % 2)
    assert EXP["RIG"]["serialize"](LAB["book"](bank), path) == raw
    cuts["at_D"] = cut(bank, ids, 0, D, "received", B)
    last = OPEN["FIRST"]["one"](bank, ids, D, X)
    bank.advance()
    assert bank.settled
    complete = EXP["RIG"]["serialize"](LAB["book"](bank), [*path, X])
    assert complete == raw + bytes(last[2:]).hex()
    cuts["catch"] = cut(bank, ids, 0, X, "received", D)
    for label, n in (("two", 2), ("three", 3), ("return", 1)):
        child = LAB["reserve"](bank, [ids[X]] * n)
        LAB["admit"](child, [ids[X]] * n, limit=0)
        if label == "return":
            while child.credit[ids[X]] == bank.credit[ids[X]] and not child.settled:
                child.advance(limit=1)
            assert child.credit[ids[X]] == bank.credit[ids[X]] + 1
            cuts[label] = cut(child, ids, n, X, "received", R)
        else:
            while child.debit[ids[X]] < bank.debit[ids[X]] + n and not child.settled:
                child.advance(limit=1)
            assert child.debit[ids[X]] == bank.debit[ids[X]] + n
            cuts[label] = cut(child, ids, n, X, "issued", L if n == 2 else D)
    return dict(
        source=source,
        prefixSHA256=hashlib.sha256(bytes.fromhex(complete)).hexdigest(),
        cuts=cuts,
    )


def take(width):
    return dict(
        faces=FACES,
        runs={
            f"{t}/{c}": trial(width, t, c) for t in (-1, 1) for c in ("flight", "last")
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = take(3)
    assert result == take(4)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "catch_current.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Two physical collars agree on four source/sense preparations, their named cut panels, and twelve multi-payment continuations."
    )
