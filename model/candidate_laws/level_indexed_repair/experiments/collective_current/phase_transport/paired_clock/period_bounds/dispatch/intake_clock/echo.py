"""Direct, freshly marked replies on the archived mask 28 books."""
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("clock.py")))
LAB, R, read = C["LAB"], C["R"], C["MEM"]["read"]
Z, Y, U, B = (C[k] for k in "ZYUB")


def echoes(books, marks, x, y, cases, repeats):
    ranks, sent = LAB["LEDGER"](books)
    g, certain = C["ordinals"](books, sent)
    assert {x, y} <= certain
    C["reports"](books, sent, [(x, y, marks)])
    C["prices"](books, ranks, sent, g, C["NORMAL"])

    def fresh(src, i, dst, j, seen):
        assert sent[src, i] == (dst, j)
        credit, k = ranks[src, i]
        at, zero = ranks[dst, j]
        assert k and not zero and at > 1
        assert seen[at-2] < credit == seen[at-1]

    def span(site, start, end):
        # Coefficients of (p,t,1) in the local difference of clock dates.
        blocks = g[site][end] - g[site][start]
        r, k = ranks[site, start]
        s, l = ranks[site, end]
        assert blocks % 2 == 0
        return blocks // 2, s - r - blocks // 2, l - k

    for n in range(repeats):
        for route, (i, j, a, b) in cases:
            send, take, reply, back = (v + 24*n for v in route)
            fresh(x, send, y, take, marks[1])
            fresh(y, reply, x, back, marks[0])
            assert span(x, send, back) == (1, b, -i)
            assert span(y, take, reply) == (0, a, j)
    return repeats * len(cases)


def check():
    panels = dict(read(LAB["FILE"], C["DIGEST"]))
    books, marks = R["decode"](panels[28])
    zy = echoes(books, marks, Z, Y, (
        ((6, 6, 7, 7), (1, 1, 0, 0)),
        ((12, 13, 14, 13), (2, 1, 0, 0)),
    ), 6)
    controls = {tuple(key): row for key, row in read(R["FILE"], R["DIGEST"])}
    ub = 0
    for u in (0, 1):
        for s in (0, 1):
            panel, pair = R["decode"](controls[28, u, s])
            changed = {x for x, word in panel.items() if word != books[x][:len(word)]}
            assert changed == ({U} if u else set()) | ({B} if s else set())
            ub += echoes(panel, pair, U, B, (
                ((8, 10-s, 12, 10), (1, 2, s, 0)),
                ((14, 16-s, 18, 17), (1, 2, s, 1)),
            ), 5)
    return zy, ub


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Fresh direct replies (Z-Y, U-B with priority controls):", check())
