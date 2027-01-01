"""Time two direct replies using only matched operations from the long trains."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "delay.py"))
R = D["A"]


def check_panel(mask, books, ranks, sent):
    groups = {x: R["L"]["groups"](w) for x, w in books.items()}
    c, other = (4, 2), (3, 3)

    def leg(x, i, y, j):
        # Coefficients of t and the issue price after removing L and the offset.
        assert sent[x, i] == (y, j)
        r, k = ranks[x, i]
        s, zero = ranks[y, j]
        assert k > 0 and zero == 0
        return s-r, -k

    def singleton(x, j):
        w = books[x]
        return w[j-2] < 3 <= w[j-1] and w[j] < 3

    def suffix(x, i, j, n):
        w = books[x]
        assert w[i-n:i] == w[j-n:j]
        assert i == n or w[i-n-1] != w[j-n-1]

    a, b = (5, 4), (4, 3)
    suffix(a, 286, 292, 24)
    suffix(b, 281, 287, 18)
    # The first two loops are the unchanged control. In the third the
    # other payer's next contribution reaches B after the reply.
    for i in (275, 281, 287):
        later = int(i == 287)
        k = i+4-later
        assert books[a][i-1:i+5] == (2, 4, 3, 0, 1, 5)
        assert books[b][i-1:k] == ((5, 1, 4, 2) if later else (5, 1, 4, 3, 2))
        assert singleton(b, i) and singleton(a, i+5)
        assert leg(a, i, b, i) == (1, -1)
        leg(b, i+1, c, i+1)
        leg(c, i+4, b, i+2)
        leg(other, i+5, b, i+3+2*later)
        assert groups[b][i] == groups[b][i+1]
        assert groups[c][i+1] == groups[c][i+4]
        assert groups[b][i+2] == groups[b][k]
        assert leg(b, k, a, i+5) == (later, -1)

    if mask not in (19, 25):
        return

    a, b = (2, 4), (3, 4)
    suffix(a, 294, 300, 294)
    for i in (287, 293, 299):
        later = int(i == 299)
        j, k = i-2-2*later, i-1
        assert books[a][i-1:i+1] == (0, 3)
        assert books[b][j-1:k] == ((3, 4, 2, 0) if later else (3, 0))
        assert singleton(a, i+1) and singleton(b, j) == (not later)
        assert leg(a, i, b, j) == (-later, -2)
        assert groups[b][j] == groups[b][k]
        assert leg(b, k, a, i+1) == (1, -1-later)
    leg(other, 295, b, 296)


def check():
    masks = []
    for mask, books, ranks, sent in D["panels"]():
        check_panel(mask, books, ranks, sent)
        masks.append(mask)
    assert masks == [19, 25, 22, 28]
    return masks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
