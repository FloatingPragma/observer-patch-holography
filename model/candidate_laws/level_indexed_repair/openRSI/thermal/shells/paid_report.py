"""Check the loading correction, two effective accounts and the paid reply."""

from fractions import Fraction as Q
from pathlib import Path

DIGEST = "2207bfe92a6e829c6e114a63adb8203bffe86b906f8d40c2c6c5eceb9f8e73ba"
HERE = Path(__file__).resolve().parent


def weights(left, right):
    return {
        19: left,
        40: right,
        8: 3 * left,
        23: 3 * right,
        21: Q(9 * left + 3 * right, 8),
        38: Q(3 * left + 9 * right, 8),
        3: Q(21 * left + 55 * right, 24),
        10: Q(55 * left + 21 * right, 24),
    }


def correction(g):
    return {
        19: 0,
        40: 0,
        8: g[8],
        23: g[23],
        21: -Q(g[21] + 3 * g[38], 8),
        38: -Q(3 * g[21] + g[38], 8),
        3: Q(g[21] + 3 * g[38], 8) + g[23] + Q(g[40], 3),
        10: Q(3 * g[21] + g[38], 8) + g[8] + Q(g[19], 3),
    }


def balance(d):
    # Use each independent issue vector. This proves the linear identity
    # for arbitrary complete turns, including grants away from the centre.
    for source in d:
        i = {u: 3 * int(u == source) for u in d}
        n = {u: d[source].count(u) for u in d}
        c = correction({u: i[u] - n[u] for u in d})
        assert weights(n[19], n[40]) == {u: n[u] + c[u] for u in d}


def accounts(left, right):
    a = Q(5, 13)
    z = Q(left - right, left + right) / a
    assert abs(z) <= 2
    base = weights(156, 156)
    shape = weights(216, 96)
    for sign in (1, -1):
        b, c = Q(145, 338), Q(6, 13)
        assert a < b < c < Q(1, 2)
        m = (1 + sign * c * z) / (1 + sign * b * z)
        for u, y in weights(left, right).items():
            s = sign * (Q(shape[u], base[u]) - 1)
            radius = 2 + 2 * (c - b) / (b - s)
            assert 0 < 2 * m < radius
            gain2 = (1 - 2 / radius) / base[u]
            assert y * gain2 == Q(left + right, 312) * (1 + sign * b * z) * (
                1 - 2 * m / radius
            )


def contrast():
    def ratio(b):
        return Q(76, 87) * (1 + b * Q(39, 95)) / (1 + b * Q(52, 145))

    assert [
        ratio(b)
        for b in (
            -1,
            Q(-1, 2),
            Q(-145, 338),
            Q(-5, 13),
            Q(5, 13),
            Q(145, 338),
            Q(1, 2),
            1,
        )
    ] == [
        Q(224, 279),
        Q(302, 357),
        Q(74, 87),
        Q(64, 75),
        Q(8, 9),
        Q(1162, 1305),
        Q(458, 513),
        Q(536, 591),
    ]
    for y in range(0, 1041, 260):
        left = 72 + 6 * y // 13
        right = 624 - left
        assert weights(left, right)[3] == Q(36 * 1040 + 45 * y, 130) + 1040 - y
        accounts(left, right)


def verify_block(W, books, rev):
    d = W["D"]

    def link(u, v):
        return books[u].count(3 + W["SLOTS"][rev, u].index(v))

    left, right = link(3, 8), link(10, 23)
    assert (left, right) == (link(21, 8), link(38, 23))
    w = weights(left, right)
    n = {u: sum(c >= 3 for c in book) for u, book in books.items()}
    g = {u: len(book) - 2 * n[u] for u, book in books.items()}
    assert sum(g.values()) == 104 * 1040 and not g[19] and not g[40]
    h = correction(g)
    assert all(w[u] == n[u] + h[u] for u in d)
    accounts(left, right)
    return left, right


def read(W):
    balance(W["D"])
    contrast()
    return W["R"]["read"](HERE / "paid_report.json.gz", DIGEST)


def report(W, rev, opening, books, row):
    message, runs = row
    assert len(runs) == 80
    left, right = verify_block(W, books, rev)
    assert message == (right > 147 * 104)
    answer = {}
    for i, (n, batch, cut, words, marks) in enumerate(runs):
        assert n == 1 + i // 2 and batch == bool(message ^ (i % 2))
        run = W["Replay"](opening, rev, 10, n, 3, 0)
        if not batch and n > 1:
            run.stock[10] = 1
            for _ in range(2):
                run.step()
                if run.words[10]:
                    break
            assert cut == len(run.words[10]) == 1 and run.words[10][0] < 3
            run.stock[10] += n - 1
        else:
            assert cut is None
        run.finish()
        assert run.report() == (words, marks)
        new = bytes(run.words[3])
        answer[n, batch] = new
        if n >= 39:
            # Retain only one local reading from this continuation.
            decoded = new[39] >= 3
            assert decoded == batch
            selected = 104 * (150 if decoded else 144)
            assert (selected == right) == (i % 2 == 0)
            if i % 2 == 0:
                assert weights(left, selected)[3] == 104 * (
                    517 if decoded else Q(2013, 4)
                )
    for n in range(1, 41):
        a, b = answer[n, True], answer[n, False]
        assert (a == b) == (n < 39)
        assert sorted(a) == sorted(b)
    assert [len(answer[j, True]) for j in (38, 39, 40)] == [42, 42, 44]
    return answer
