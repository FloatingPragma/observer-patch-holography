"""Read a future payment response on 11's signed contacts alone."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "price_turn.py"))
P, B, SHORT = T["P"], T["B"], T["SHORT"]
D = P["D"]
DOORS = P["SLOTS"][11]
# Chosen after inspecting the candidate responses. Each row is a permutation
# of two copies of SHORT. No clearance signals are passed to the reader.
# fmt: off
BLOCKS = (
    (7, 5, 7, 15, 15, 11, 9, 3, 11, 9, 13, 17, 17, 5, 5, 3, 11, 11, 13, 3, 5, 19, 3, 19),
    (11, 13, 3, 9, 5, 9, 17, 11, 11, 15, 3, 17, 5, 13, 3, 15, 11, 5, 7, 5, 19, 7, 19, 3),
    (13, 5, 7, 13, 7, 19, 19, 3, 5, 11, 5, 15, 3, 17, 11, 11, 5, 9, 3, 3, 17, 11, 9, 15),
    (11, 19, 11, 7, 3, 3, 11, 17, 9, 13, 9, 15, 5, 17, 11, 3, 7, 5, 13, 5, 3, 15, 5, 19),
    (19, 3, 3, 15, 11, 3, 5, 15, 17, 7, 5, 19, 17, 13, 3, 11, 13, 5, 9, 7, 5, 9, 11, 11),
    (13, 15, 3, 9, 13, 15, 9, 7, 7, 17, 19, 5, 5, 11, 5, 19, 5, 17, 3, 11, 3, 3, 11, 11),
)
# fmt: on
SIZES = (5439, 9328, 10382, 10577, 10614, 10622)
HARD = (
    ((12, 17, 34), (17, 23, 23)),
    ((9, 19, 37), (9, 30, 30)),
    ((17, 19, 37), (17, 30, 30)),
    ((12, 26, 34), (23, 23, 26)),
    ((1, 6, 6), (2, 6, 6)),
    ((12, 29, 34), (12, 30, 34)),
)


def read(h, grants):
    """Clear each single unit. Encode as ordinary priority for either order."""
    h = list(h)
    book = bytearray()
    for u in grants:
        while u != 38:
            turn = h[u]
            v = D[u][turn]
            if u == 11:
                book.append(248 + turn)
            if v == 11:
                book.append(251 + DOORS.index(u))
            h[u] = (turn + 1) % 3
            u = v
    return tuple(h), bytes(book)


def tied(h, g):
    """Check all 12! / 8 permutations without assuming equal grant boundaries."""
    assert h != g
    seen = {}

    def visit(left, ha, hb, a, b):
        # The two prefixes can have different lengths. Cancel only their common
        # part. Every route to this remaining bag must agree on future doors
        # and both unmatched tails before we can reuse a checked subtree.
        if left in seen:
            assert seen[left] == (ha, hb, a, b)
            return
        seen[left] = (ha, hb, a, b)
        if not left:
            assert ha == h and hb == g and not a and not b
        for i, u in enumerate(left):
            if i and left[i - 1] == u:
                continue
            child = left[:i] + left[i + 1 :]
            x, first = read(ha, [u])
            y, second = read(hb, [u])
            s, t = a + first, b + second
            n = min(len(s), len(t))
            assert s[:n] == t[:n]
            visit(child, x, y, s[n:], t[n:])

    visit(tuple(sorted(SHORT)), h, g, b"", b"")
    assert len(seen) == 1728


def check():
    seed = P["opening"]()[0]
    starts = dict.fromkeys(
        P["MENU"] + list(combinations_with_replacement(range(38), 3))
    )
    heads = {p: tuple(B["prepare"](seed, p)) for p in starts}
    assert len(heads) == 10707 and len(set(heads.values())) == 10622
    for p, q in HARD:
        tied(heads[p], heads[q])
    print("Six distinct pairs survive every ordering of the twelve grants.")
    books = dict.fromkeys(heads.values(), b"")
    for block, size in zip(BLOCKS, SIZES, strict=True):
        assert Counter(block) == Counter(SHORT * 2)
        for h in books:
            after, word = read(h, block)
            assert after == h and len(word) == 56
            books[h] += word
        assert len(set(books.values())) == size
        print("Distinct contact books", size, flush=True)
    inverse = {w: h for h, w in books.items()}
    assert len(inverse) == len(books)
    assert len({w[:312] for w in books.values()}) == len(books)
    assert books[heads[(18, 22, 29)]][:311] == books[heads[(18, 22, 30)]][:311]
    masked = {bytes(x if x >= 251 else 0 for x in w) for w in books.values()}
    payers = {bytes(x for x in w if x >= 251) for w in books.values()}
    signs = {bytes(x >= 251 for x in w) for w in books.values()}
    print(
        "Hidden outgoing doors, payers only, signs only",
        len(masked),
        len(payers),
        len(signs),
    )
    assert (len(masked), len(payers), len(signs)) == (10622, 10612, 9944)
    return inverse


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
