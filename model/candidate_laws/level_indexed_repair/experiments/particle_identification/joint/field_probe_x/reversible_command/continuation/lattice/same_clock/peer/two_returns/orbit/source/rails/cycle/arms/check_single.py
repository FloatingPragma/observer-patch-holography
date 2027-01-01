"""Check both readings, the unseen outer responses and the dimension bounds."""

from itertools import permutations, product
from math import cos, pi, prod, sqrt
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("check.py")))
# Predictions for C leading D by d steps. Construct them from the two
# verified return words independently of the new acquisitions.
M = (8, 2, 4, 6, 0, 6, 4, 2)
INDEX = {(M[d], M[(d + 1) % 8]): d for d in range(8)}


def p_read(marks, first):
    # Only the credits on direct payments from H enter this reading.
    deltas = [marks[i + 4] - marks[i] for i in range(first, first + 40, 5)]
    assert set(deltas) <= {6, 7, 8}
    return sum(x != 7 for x in deltas)


def h_read(pair, first):
    signs = [
        [sum(branch[i - 1 : i + 3]) - 1 for i in range(first, first + 40, 5)]
        for branch in pair
    ]
    assert all(sorted(x) == [0] * 4 + [1] * 4 for x in signs)
    return sum(x == y for x, y in zip(*signs, strict=True))


def before(lab, row, cut):
    words = bytes.fromhex(row["words"][0])
    door = lab["near"][0].index(lab["ids"][1])
    # Include P's receipts after H's payment, stop just before P's next turn.
    end = [j for j, x in enumerate(words) if x == door][cut]
    return words[:end], row["front"][0][: sum(x >= 3 for x in words[:end])]


def measure(lab, row):
    C["replay"](lab, row, "", 64)
    n = 1 + len(row["pulses"])
    marks = C["buyer"](lab, row, 0, 64 * n)[0]
    pair = C["buyer"](lab, row, 1, 64 * n)[1]
    answers = []
    for block in range(n):
        # Independent choices of start. Each set must itself be a singleton.
        starts = range(64 * block + 16, 64 * block + 24)
        # Matched windows agree separately, including which equal outcome.
        for j in range(starts.start, starts.stop + 35):
            c, d = (sum(w[j - 1 : j + 3]) - 1 for w in pair)
            assert c in (0, 1) and d in (0, 1)
            assert marks[j + 4] - marks[j] == 6 + c + d
        (a,) = {p_read(marks, i) for i in starts}
        (b,) = {h_read(pair, i) for i in starts}
        assert a == b
        answers.append(a)
    return answers


def records():
    cases = C["load"]("one_unit")
    assert [(x["level"], x["side"]) for x in cases] == [
        (2, 1),
        (2, 2),
        (202, 1),
        (202, 2),
    ]
    for case in cases:
        lab = next(
            x
            for x in C["load"]("arms" + str(case["level"]))
            if x["side"] == case["side"]
            and not x["priority_reversed"]
            and not x["bias"]
        )
        assert lab["ids"] == case["ids"]
        rows = case["rows"]
        assert len(rows) == 22
        table = []
        for d in range(-3, 5):
            stock = lab["stock"][:]
            stock[6 if d >= 0 else 8] += abs(d)
            a, b = rows[f"near{d}"], rows[f"outer{d}"]
            assert stock == a["stock"] == b["stock"]
            assert a["pulses"] == [6] * 8 and b["pulses"] == [6, 9]
            assert before(lab, a, 128) == before(lab, b, 128)
            near, outer = measure(lab, a), measure(lab, b)
            assert near == [M[(d + i) % 8] for i in range(9)]
            phase = INDEX[tuple(outer[:2])]
            forecast = M[(phase + 1 - 3) % 8]
            assert phase == d % 8 and outer[2] == forecast
            assert near[2] + outer[2] == 8
            table.append((d, outer[0], outer[1], forecast))
        assert sum(f != 4 for _, _, _, f in table) == 6
        for k in range(1, 4):
            a, b = rows[f"near{k}"], rows[f"near{-k}"]
            quiet = []
            for d in (k, -k):
                row = rows[f"quiet{d}"]
                assert not row["pulses"] and row["stock"] == rows[f"near{d}"]["stock"]
                assert measure(lab, row) == [M[d]]
                assert before(lab, row, 64) == before(lab, rows[f"near{d}"], 64)
                quiet.append((row["words"][0], row["front"][0]))
            assert quiet[0] == quiet[1]
            if k == 2:
                assert [C["buyer"](lab, r, 0, 66)[0][65] for r in (a, b)] == [114, 115]
            assert before(lab, a, 64) == before(lab, b, 64)
            assert before(lab, a, 128) != before(lab, b, 128)
        print(case["level"], case["side"], table)


def determinant(rows):
    return sum(
        (-1) ** sum(a > b for j, a in enumerate(p) for b in p[j + 1 :])
        * prod(row[p[j]] for j, row in enumerate(rows))
        for p in permutations(range(len(rows)))
    )


def models():
    assert len(INDEX) == 8
    for word in ("10100100", "10010100"):
        w = list(map(int, word)) * 4
        signs = [sum(w[i : i + 4]) - 1 for i in range(8)]
        assert (
            tuple(
                sum(signs[j] == signs[(j + d) % 8] for j in range(8)) for d in range(8)
            )
            == M
        )
    assert determinant([[M[(j + k) % 8] for k in range(5)] for j in range(5)]) == 1024
    alpha = (1 - 1 / sqrt(2)) / 2
    for j, m in enumerate(M):
        # Both matrix constructions give this expectation.
        c = alpha * cos(pi * j / 4) + (1 - alpha) * cos(3 * pi * j / 4)
        assert abs(4 * (1 + c) - m) < 1e-12
    # The eight classical labels have unbiased answers. Conditioning on
    # the preparation sign gives the actual probabilities by direct count.
    labels = []
    for y in product((-1, 1), repeat=4):
        if sum(a != b for a, b in zip(y, y[1:])) <= 1:
            labels.append(tuple((-1) ** i * v for i, v in enumerate(y)))
    assert len(labels) == 8
    labels = [x + tuple(-a for a in x) for x in labels]
    for j, k in product(range(8), repeat=2):
        allowed = [x for x in labels if x[-j] == 1]
        assert (
            len(allowed) == 4 and 2 * sum(x[k] == 1 for x in allowed) == M[(j + k) % 8]
        )
        assert all(x[j:] + x[:j] in labels for x in labels)
    print("5x5 determinant 1024, eight cyclic labels, both matrix fits")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    models()
    records()
