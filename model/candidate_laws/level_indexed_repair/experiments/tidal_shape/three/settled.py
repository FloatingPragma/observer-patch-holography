"""Continue the three fixed-link controls through full settlement, in both orders."""

from dataclasses import replace
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PARTICLES = LAW / "experiments/particle_identification"
sys.path.insert(0, str(PARTICLES))
from sphere202 import Settlement, front_opening, peer  # noqa: E402
from opening import prepare  # noqa: E402

W, S, R = 2035, 2044, 2038
C = run_path(str(PARTICLES / "joint/coast_masses/read.py"))
ARCHIVE = C["load"](PARTICLES / "joint/frequency/books.json.gz")


def address(a, i):
    return 2 * int(a.names[i // 2]) + int(i % 2) if i < a.sink else -1


def trials(mesh, loc, reference, side, hand):
    stock = np.zeros_like(mesh.stock)
    stock[loc(W)] = 55
    stock[loc(R)] = 55 if reference else 0
    stock[loc(S)] = 1
    turns = mesh.hand.copy()
    for i in range(mesh.sink):
        turns[i] = random.Random(743 * address(mesh, i) + 25).randrange(3)
    turns[loc(S)], turns[loc(W)] = side, hand
    a = replace(mesh, stock=stock, hand=turns, mask=np.zeros_like(mesh.mask))
    first = Settlement(a).advance()
    other = Settlement(a).advance(reverse=True)
    assert first.settled and other.settled
    assert np.array_equal(first.tape, other.tape)
    assert np.array_equal(first.start, other.start)
    doors, books = {}, {}
    for i in np.flatnonzero(first.credit[:a.sink] + first.debit[:a.sink]):
        u = address(a, i)
        doors[u] = [address(a, v) for v in a.near[i]]
        books[u] = first.words(int(i)).tobytes().hex()
    return doors, books, int(first.stock[a.sink])


def check():
    digest = sha256()
    full = {}
    for level, width in ((202, 12), (202, 13), (3, None), (4, None), (5, None)):
        a, loc = front_opening(width) if width else (prepare(level, stock=1), int)
        for (reference, side), hand in product(((1, 2), (0, 2), (1, 0)), range(3)):
            name = f"divider/1{reference}/{side}/{hand}"
            doors, books, loss = trials(a, loc, reference, side, hand)
            old = ARCHIVE["cases"][name]
            for u in (W, S):
                assert doors[u] == ARCHIVE["doors"][str(u)]
                assert books[u].startswith(old[str(u)])
            if width == 12:
                assert not loss
                assert all(books[int(u)].startswith(w) for u, w in old.items())
                full[name] = doors, books, loss
            ref_doors, ref_books, _ = full[name]
            if level in (5, 202):
                assert (doors, books, loss) == full[name]
            elif level == 4:
                changed = {u for u in books if books[u] != ref_books[u]}
                assert books.keys() == ref_books.keys() and not loss
                assert changed == ({1587, 1729} if reference else set())
                assert {u for u in doors if doors[u] != ref_doors[u]} == changed
            else:
                assert loss == 3 * reference and books[W] != ref_books[W]
            if level == 5:
                # The recursive neighbour reader cannot consult any root table.
                for u, adjacent in doors.items():
                    assert u < 2 * 4**5 and (u // 2) % 257 != 139
                    for slot, v in enumerate(adjacent):
                        h, _ = peer({}, 5, u // 2, slot)
                        assert v == 2 * h + 1 - u % 2
                        assert h % 257 != 139
            if width != 13:
                digest.update(json.dumps([level, name, doors, books, loss],
                                         sort_keys=True, separators=(",", ":")).encode())
        print(level, width, "nine preparations in both orders")
    assert digest.hexdigest() == "10c1e69e59dda58a95c0bcd6caec372c9173f0dd911ba3efd24cc9713a11b179"
    print("Combined manifest", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
