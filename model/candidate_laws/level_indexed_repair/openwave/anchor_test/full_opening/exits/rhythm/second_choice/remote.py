"""A single early grant and the other receiver's first payer. See REMOTE.md."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dimensions.py"))
G = D["G"]
W = G["W"]
A, B = 5170, 4720
FOUR = G["FOUR"]
CHAIN = (
    (4720, 5, 4509, 3),
    (4509, 4, 4724, 3),
    (4724, 6, 4511, 3),
    (4511, 4, 4726, 3),
    (4726, 4, 4947, 3),
    (4947, 4, 5170, 1),
)


def chain(words):
    # Positions start at one after the joint clearance. Match by directed ordinal.
    previous, mark = B, 3
    for u, i, v, j in CHAIN:
        assert previous == u and mark < i
        d = G["links"][u].index(v)
        r = 3 + G["slots"][v].index(u)
        assert (words[u][i - 1], words[v][j - 1]) == (d, r)
        assert words[u][:i].count(d) == words[v][:j].count(r)
        previous, mark = v, j
    assert (previous, mark) == (A, 1)


def three_dimensions(pairs, answers):
    # Coordinate effects on sum(x)=0. A single cell response returns BOTH
    # signed books, using its empirical law independent of the pool label.
    for axis in (0, 1):
        for value in "01":
            pool = [h for h in FOUR if answers[h][axis] == value]
            x = [0] * 4
            for sign, h in zip((1, -1), pool, strict=True):
                x[int(answers[h], 2)] = sign
            assert sum(x) == 0 and sum(z * z for z in x) == 2
            prediction = Counter()
            for h in FOUR:
                prediction[pairs[h]] += Q(x[int(answers[h], 2)] ** 2, 2)
            assert prediction == D["probabilities"](pairs[h] for h in pool)


def audit(rev, trials, eleven):
    assert G["slots"][A] == [4945, 4947, 5401]

    def book(h, j, rows):
        # Canonical incoming contact numbers, retaining the order of receipt.
        words = {}
        for u, s in rows:
            w = bytes.fromhex(s)
            assert all(x // 8 == 31 for x in w)
            words[u] = bytes(
                5 + len(G["slots"][u]) - x % 8 if rev and x % 8 >= 3 else x % 8
                for x in w
            )
        assert words == G["run"](h, (2 * j - 1,), rev)
        return words

    records = {
        (h, j): book(h, j, rows)
        for h, j, n, _, rows in trials
        if h in eleven and n == 1 and j in range(2, 6)
    }

    def payer(h, j, u, k):
        return [G["slots"][u][x - 3] for x in records[h, j][u] if x >= 3][k - 1]

    answers = {
        h: str(int(payer(h, 2, B, 4) == 4505)) + str(int(payer(h, 4, B, 5) == 4941))
        for h in eleven
    }
    assert [answers[h] for h in FOUR] == ["00", "01", "10", "11"]
    for j in range(2, 6):
        for u in (A, B):
            assert len({tuple(sorted(records[h, j][u])) for h in eleven}) == 1
        three_dimensions(
            {h: (records[h, j][A], records[h, j][B]) for h in FOUR}, answers
        )
        for h in eleven:
            yes = answers[h] == "00"
            assert payer(h, j, A, 1) == (4947 if j == 2 and yes else 5401)
            swapped = rev and h == 5638 and j == 2
            assert payer(h, j, A, 4) == (
                4947 if j != 4 and yes and not swapped else 5401
            )
    chain(records[5636, 2])
    assert len({records[h, 5][B] for h in FOUR}) == 1
    measured = {}
    for axis in (0, 1):
        for value in "01":
            pool = [h for h in FOUR if answers[h][axis] == value]
            measured[axis, value] = Q(
                sum(payer(h, 2, A, 1) == 4947 for h in pool), len(pool)
            )
    a, b = measured[0, "0"], measured[0, "1"]
    assert (a, b) == (Q(1, 2), 0)
    prediction = (a + b) / 2
    observed = (measured[1, "0"], measured[1, "1"])
    assert prediction == Q(1, 4) and observed == (Q(1, 2), 0)
    # Sharp bound on the marginals for joint data, with B's measurement fixed.
    worst = max(abs(r - prediction) for r in observed)
    assert worst == (observed[0] - observed[1]) / 2 == Q(1, 4)
    print(
        "Reverse priority",
        rev,
        "qubit forecast",
        prediction,
        "twice, recorded",
        *observed,
    )


def check():
    eleven = G["experiment"]()
    assert [sum(G["book"][u][3:]) for u in (A, B)] == [215, 329]
    assert all(G["run"](h, ())[A][0] == 5 for h in eleven)
    for rev, trials in G["data"]("paid_return.json.gz", W["DIGEST"]):
        audit(rev, trials, eleven)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
