"""Exact predictions from the two parent lists. No native books are opened."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd

PARENTS = (
    (0, 3, 4, 5, 2, 7, 7, 9, 10, 11),
    (0, 3, 3, 5, 2, 7, 8, 9, 9, 11),
)
EXPECTED = (
    (
        (55, 21, 54),
        (377, 165, 125),
        309894,
        53130,
        (20735, 54288, 62205, 53130),
        (85974, 139104, 84816),
        ((32655, 52941, 0), (52870, 85714, 85714)),
        ((38445, 62205, 0), (49396, 79924, 79924)),
    ),
    (
        (55, 24, 22),
        (368, 141, 153),
        302496,
        52965,
        (20240, 51888, 60720, 52965),
        (82818, 135783, 83895),
        ((37392, 60504, 0), (48298, 78151, 78151)),
        ((32007, 51888, 0), (51529, 83536, 83536)),
    ),
)


def branch(parent, node=0):
    """Configuration counts and a cyclic word for a coprime branch."""
    kids = [i for i, v in enumerate(parent) if v == node]
    sub = [branch(parent, i) for i in kids]
    assert len(sub) <= 2
    sub += [(1, 0, "0")] * (2 - len(sub))
    (s, u, x), (t, v, y) = sub
    total = 3 * s * t - u * t - v * s
    returns = s * t
    assert gcd(total, returns) == gcd(s, t) == 1
    word = "".join(
        "0" * (int(x[i % s] == "0") + int(y[i % t] == "0")) + "1"
        for i in range(returns)
    )
    assert len(word) == total and word.count("1") == returns
    return total, returns, word


def words(word, k):
    pair = word + word
    return {pair[j : j + k] for j in range(len(word))}


def marked_histories(word, width):
    """Chronologically reversed receipt marks at cleared entrances."""
    repeated = word * 3
    histories = []
    for j in range(len(word), 2 * len(word)):
        for lag in range(3):
            if lag == 2 and word[j % len(word)] == "1":
                continue
            answer = j - int(lag == 2)
            marks = bytearray(width)
            for i in range(lag, width, 3):
                marks[i] = int(repeated[answer - (i - lag) // 3])
            assert any(marks[:2]) == (word[j % len(word)] == "1")
            histories.append((bytes(marks), j % len(word)))
    return histories


def separated(histories):
    return len(dict(histories)) == len(set(histories))


def advance(last, doors):
    step = list(last)
    v = 0
    while v >= 0:
        step[v] = (step[v] + 1) % 3
        v = doors[v][step[v]]
    return tuple(step), str(int(v == -1))


def cycle(doors, first):
    cur = first
    seen = set()
    bits = []
    while cur not in seen:
        seen.add(cur)
        cur, value = advance(cur, doors)
        bits.append(value)
    assert cur == first
    return "".join(bits)


def check_orders(parent, expected):
    total, r, k = expected
    t, u, word = branch(parent)
    assert (t, u) == (total, r)
    assert len(words(word, k - 1)) < t == len(words(word, k))
    history = marked_histories(word, 3 * k - 1)
    assert separated(history) and not separated([(w[:-1], j) for w, j in history])
    assert not separated([(w[:1], word[j]) for w, j in history])
    choices = []
    for i, p in enumerate(parent):
        children = [j for j, q in enumerate(parent) if q == i]
        other = children + [-2] * (2 - len(children))
        choices.append({(p, *other), (p, *reversed(other))})
    count = 0
    for doors in product(*choices):
        # The all-parent assignment is legal. Enumerate only this exterior.
        ans = cycle(doors, (0,) * len(doors))
        assert len(ans) == t and ans in word + word
        count += 1
    # After this many grants all branch doors have been used at least once.
    depth = [0]
    for i in parent[1:]:
        depth.append(depth[i] + 1)
    assert 3 ** max(depth) + k + 1 <= 8192 // (3 if len(parent) == 4 else 27)
    print("  branch", expected, "cyclic orders", count)
    return word


def log_bounds(x):
    """Bounds on log(x) for x >= 1 from a positive series."""
    assert x >= 1
    y = (x - 1) / (x + 1)
    n = 50
    lo = 2 * sum(y**j / j for j in range(1, 2 * n, 2))
    hi = lo + 2 * y ** (2 * n + 1) / ((2 * n + 1) * (1 - y * y))
    assert hi - lo < F(1, 10**18)
    return lo, hi


def entropy(*groups):
    """H(column given row), including one row for unconditional entropy."""
    n = sum(map(sum, groups))
    lo = hi = F(0)
    for row in groups:
        for count in row:
            if count:
                lower, upper = log_bounds(F(sum(row), count))
                lo += F(count, n) * lower
                hi += F(count, n) * upper
    return lo, hi


def census(t, r, s, u):
    """Sum the 27 central door possibilities over four pairs of return marks."""
    count = Counter()
    for m, n in product(range(2), repeat=2):
        weight = (r if m else t - r) * (u if n else s - u)
        for a, b, c in product("BEX", "AEC", "BEX"):
            if (m and a == "X") or (n and c == "X"):
                continue
            if (a, b) == ("B", "A") or (c, b) == ("B", "C"):
                continue
            count[a, b, c, m, n] = weight
    return count


def check_layout(layout):
    first, second, size, replies, direct, b0, a0, c0 = EXPECTED[layout]
    parents = PARENTS[layout]
    left = (-1,) + tuple(j - 3 for j in parents[1:4])
    right = (-1,) + tuple(j - 7 for j in parents[5:])
    assert parents[0] == 0 and parents[4] == 2
    wa = check_orders(left, first)
    wc = check_orders(right, second)
    t, r, _ = first
    s, u, _ = second
    a, c = 3 - F(r, t), 3 - F(u, s)
    delta = 1 / (3 * a * c - a - c)
    assert delta == F(55, 822) and t * s / delta == size
    data = census(t, r, s, u)
    assert sum(data.values()) == size
    chosen = tuple(
        sum(v for label, v in data.items() if all(label[i] == "E" for i in indices))
        for indices in ((0, 1, 2), (1, 2), (0, 2), (0, 1))
    )
    assert chosen == direct == (t * s, t * s * a, 3 * t * s, t * s * c)
    b = tuple(sum(v for x, v in data.items() if x[1] == d) for d in "AEC")
    assert b == b0
    assert b == (t * s * (a - 1) * c, t * s * a * c, t * s * a * (c - 1))

    def marked(i):
        return tuple(
            tuple(
                sum(v for x, v in data.items() if x[i] == d and x[3 + i // 2] == m)
                for d in "BEX"
            )
            for m in (1, 0)
        )

    assert (marked(0), marked(2)) == (a0, c0)
    for rows, other, here in ((a0, c, a), (c0, a, c)):
        toward, exit_, branch_ = (sum(col) for col in zip(*rows, strict=True))
        assert 2 + F(branch_, exit_) == here
        ratio = F(toward, exit_)
        assert (1 - ratio) / (2 - 3 * ratio) == other
        assert F(sum(rows[0]), toward + exit_) == 3 - here
        assert rows[0][0] * rows[1][1] == rows[1][0] * rows[0][1]
    turns = [t * s * (3 * c - 1), t * s * c, t * s]
    assert turns[1] == replies
    for i, p in enumerate(parents, 3):
        denom, numer, _ = branch(left, i - 3) if i < 7 else branch(right, i - 7)
        turns.append(turns[p] * F(numer, denom))
    for j, v in enumerate(turns):
        neighbours = [i for i, x in enumerate((None, 0, 1) + parents) if i and x == j]
        if j:
            neighbours.append(((None, 0, 1) + parents)[j])
        assert 3 * v - sum(turns[i] for i in neighbours) == size * (j == 0)
    assert all(F(x).denominator == 1 for x in turns)
    assert gcd(size, *map(int, turns)) == 1
    print("  shape", a, c, "return counts", sum(a0[0]), sum(c0[0]), "turns", *turns)
    return (wa, wc), (a, c), (entropy(*a0), entropy(b), entropy(*c0))


def both_roots():
    # L_ij is the conditional entropy times the number of central choices.
    costs = {}
    for i, j in product(range(2), repeat=2):
        row = (5 - 2 * j, 8 - 3 * j, (1 - i) * (8 - 3 * j))
        costs[i, j] = tuple(v * sum(row) for v in entropy(row))
    for j in range(2):
        assert costs[0, j][0] - costs[1, j][1] > (13 if not j else 8)
    for i in range(2):
        assert costs[i, 0][1] - costs[i, 1][0] < (9 if not i else 4)


def main():
    both_roots()
    (x, s, h), (y, t, u) = map(check_layout, range(2))
    for old, new in zip(x, y, strict=True):
        assert words(old, 10) & words(new, 10) == {"0101001010"}
        assert not words(old, 11) & words(new, 11)
        h0, h1 = ({z for z, _ in marked_histories(w, 32)} for w in (old, new))
        assert not h0 & h1
        assert {z[:-1] for z in h0} & {z[:-1] for z in h1}
    print("One common ten-answer word at both ends, no common eleven-answer word.")
    assert s[0] > t[0] and s[1] < t[1] and sum(s) > sum(t)
    bounds = ((-19306724, -19306722), (1514, 1515), (19318702, 19318705))
    for letter, (a, b), (c, d), (lo, hi) in zip("ABC", h, u, bounds, strict=True):
        assert F(lo, 10**9) < c - b <= d - a < F(hi, 10**9)
        print("Entropy change", letter, "between", lo, hi, "in billionths of a nat")
    # Two indistinguishable histories with identical leaf branches.
    doors = ((-1, 1, 2), (0, -2, -2), (0, -2, -2))
    assert cycle(doors, (0, 1, 2)) == cycle(doors, (0, 2, 1))
    print("Two-leaf control has indistinguishable answers.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
