"""Change only U's priority. Compare B's complete word and both readers' marks."""

from dataclasses import replace
from itertools import groupby, permutations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dispatch.py"))
LAB = D["LAB"]
BOOK = run_path(str(HERE.parent / "loop_test/check.py"))
B, U = LAB["B"], (-1, 1)
DESIGN = (202, 1, True, 4, 28)


def baseline():
    (books,) = [b for key, b, _ in BOOK["LAB"]["records"](True) if key == DESIGN]
    return books


def predict(books, priority):
    """Form receipt groups by consecutive receipts. Follow matched payment ordinals."""
    changed = books.copy()
    order = []
    for receiving, ops in groupby(books[U], lambda x: x >= 3):
        block = list(ops)
        if receiving:
            assert len(block) == len(set(block))
            block.sort(key=priority.index)
        order.extend(block)
    changed[U] = tuple(order)
    _, inc, _, _ = BOOK["graph"](changed)

    def marks(x, y):
        credits = {i: 0 for i, v in enumerate(changed[y]) if v >= 3}
        for n, i in enumerate(credits, 1):
            credits[i] = n
        return tuple(
            max(
                (credits.get(k, 0) for z, k in BOOK["closure"](inc, (x, i)) if z == y),
                default=0,
            )
            for i, op in enumerate(changed[x])
            if op >= 3
        )

    return tuple(order), marks(U, B), marks(B, U)


def rankings():
    _, sites, _, _, offsets = LAB["panel"](202, 1, False)
    decode = BOOK["LAB"]["BOOK"]["READ"]["READ"]["decode"]
    h = sites[U]
    initial = tuple(decode(h, offsets[h], True, "030405"))
    return initial


def forecast():
    books = baseline()
    rows = {p: predict(books, p) for p in permutations(rankings())}
    assert rows[rankings()] == (books[U], D["MARKS_U"], D["MARKS_B"])
    for p, (word, at_u, at_b) in rows.items():
        assert at_b == D["MARKS_B"]
        early = p.index(5) < p.index(4)
        assert at_u[23:26] == (24, 27 if early else 24, 27)
        assert word[47:52] == (3, 2, *((5, 4) if early else (4, 5)), 0)
    return rows


def verify():
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import (
        registration,
    )

    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    _, sites, keep, _, off = LAB["panel"](202, 1, False)
    common = None
    rows = forecast()
    for priority, (word, at_u, at_b) in rows.items():

        def reorder(opening, u, b):
            updated = opening.priority.copy()
            updated[u] = opening.priority[u, [rankings().index(k) for k in priority]]
            return registration(replace(opening, priority=updated), u, b)

        for reverse in (False, True):
            (pair,), books = LAB["capture"](mirror, reorder, DESIGN, reverse, (U,))
            by_site = dict(zip(keep, books, strict=True))
            actual = bytes.fromhex(by_site.pop(U))
            assert (
                tuple(
                    (code % 8 + off[sites[U]]) % 3
                    if code % 8 < 3
                    else priority[code % 8 - 3]
                    for code in actual
                )
                == word
            )
            if common is None:
                common = by_site
            assert common == by_site
            assert pair[1] == [list(at_u), list(at_b)]
    return len(rows), len(common), len(bytes.fromhex(common[B]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Settings, unchanged other books, B entries", verify())
