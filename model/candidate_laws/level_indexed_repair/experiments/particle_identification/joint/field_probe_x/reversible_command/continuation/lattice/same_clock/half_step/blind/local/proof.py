"""Enumerate every legal serial order near the two local trigger experiments."""

from collections import Counter
from functools import cache

N, W, P, Z = range(4)


def orders(hands, active, issues, credits, grants):
    """Payers cost one unit. Keep only N's signed word, with -1 for its next issue."""

    @cache
    def visit(h, a, q, c):
        result = Counter()
        for u, stock in enumerate(a):
            if not stock:
                continue
            # Leaf door zero goes to N. Its other two buyers are passive.
            v = h[u] + 1 if u == N else N if h[u] == 0 else -1
            b = list(a)
            b[u] -= 1
            d = q + (u == N)
            x = list(h)
            x[u] = (x[u] + 1) % 3
            y = list(c)
            if grants and u == N and d == 42:
                b[N] += 2
            if v >= 0:
                b[v] += 1
                y[v] += 1
                if grants and v == N and y[v] == 15:
                    b[N] += 1
                if v in grants and y[v] == grants[v]:
                    b[v] += 1
            symbol = (-1,) if u == N else (u,) if v == N else ()
            for (word, t, e, z), n in visit(tuple(x), tuple(b), d, tuple(y)).items():
                result[symbol + word, t, e, z] += n
        if not result:
            result[(), h, q, c] = 1
        return result

    return visit(hands, active, issues, credits)


def local(p, z):
    # N just received from Z and takes the three grants on its 14th receipt.
    table = orders((0, 1, 1, 1), (4, 0, 0, 0), 38, (14, 12, 12, 12), {P: p, Z: z})
    assert all(
        (hands, debit, credits) == ((1, 2, 2, 2), 48, (17, 16, 15, 15))
        for _, hands, debit, credits in table
    )
    return {word: n for (word, *_), n in table.items()}


def pulse(early, k):
    # N just issued to W. Only that payment and k newly advanced units remain active.
    h = (1, 2, int(early == Z) * 2, int(early == P) * 2)
    # The late source is withheld until clearance. No automatic grants in this case.
    out = Counter()
    for (w, *_), n in orders(h, (k, 1, 0, 0), 42, (14, 14, 13, 13), {}).items():
        out[w] += n
    return out


def first(words):
    return {next(x for x in w if x >= 0) for w in words}


def check():
    for u, n in ((P, 60), (Z, 34)):
        t = pulse(u, 2)
        assert first(t) == {u} and sum(t.values()) == n
        # If only one grant advances, follow the withheld payer through the next
        # clearance in the native run. Silence is never scored as an answer.
        print("Advanced", u, n, "orders", len(t), "words")
    short = local(13, 14), local(14, 13)
    assert set(short[0]) == set(short[1]) and len(short[0]) == 39
    for grants, count in (((13, 15), 3427581), ((15, 13), 4724574)):
        t = local(*grants)
        assert sum(t.values()) == count
        assert first(t) == ({P} if grants[0] == 13 else {Z})
        print("Local", grants, count, "orders", len(t), "words")
    return short


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
