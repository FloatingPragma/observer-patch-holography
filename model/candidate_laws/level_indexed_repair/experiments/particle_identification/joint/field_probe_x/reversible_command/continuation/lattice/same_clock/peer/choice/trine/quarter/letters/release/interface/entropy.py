"""A local comparison of two entropy slopes on the same change of preparation."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "check_two.py"))
U = run_path(str(HERE / "check.py"))
Q, get = T["Q"], T["get"]


def source(t):
    counts = Counter(list(Q["enroll"](0)) + 2 * list(Q["enroll"](1)))
    assert 0 <= t <= 5 and len(counts) == 32
    for x in range(8):
        counts[5, x] += t - 1
        counts[7, x] -= t - 1
        assert counts[5, x] == t + 3 * (x.bit_count() % 2)
        assert counts[7, x] == 5 - t
    assert counts.total() == 96 and min(counts.values()) >= 0
    return counts


def law(obs, t):
    table = Counter()
    for key, n in source(t).items():
        table[obs[key]] += n
    return table


def receiver(lab, trial):
    assert trial["mount"] == lab["mount"]
    r = trial["receiver"]
    y = trial["outlet"]
    result, classes = {}, {}
    for v, x in product(range(8), repeat=2):
        tag = f"{v}{x}0"
        old = bytes.fromhex(lab["records"][tag + "7"][str(r)])
        shot = trial["rows"][tag]
        tail = bytes.fromhex(shot["words"][str(r)])
        front = tuple(shot["front"])
        assert len(old) == 2 and len(tail) == 1
        assert U["C"]["indices"](old + tail) == [0, 2] and len(front) == 2
        assert lab["chart"][str(r)][1][old[0] % 8 - 3] == y
        assert old[0] // 8 == int(shot["outlet"], 16) // 8
        # Only this reader's own first receipt and second clock entry.
        pair = U["C"]["sign"](old[0]), 1 - 2 * front[1]
        result[v, x] = pair
        assert classes.setdefault(pair, (old + tail, front)) == (old + tail, front)
    assert len(classes) == 4
    return result


def fixed(lab, name):
    _, date, digest = U["CASES"][name]
    archive = get(HERE / (name + ".json.gz"), digest)
    assert archive["mount"] == lab["mount"]
    for q in range(4):
        obs = {}
        for v, x in product(range(8), repeat=2):
            shot = archive["rows"][f"{v}{x}0{q}"]
            words = [
                bytes.fromhex(shot["words"][str(h)])
                for _, h in U["payees"](lab["cells"], q)
            ]
            obs[v, x] = U["detect"](words, shot["front"], date)
        # By linearity the two endpoints suffice.
        assert law(obs, 0) == law(obs, 5)


def verify(lab, shots, name):
    fixed(lab, name)
    b, c = (receiver(lab, s) for s in shots)
    for t in (0, 1, F(25, 13), 2, 3, 5):
        same, diff = 36 - 4 * t, 12 + 4 * t
        assert law(b, t) == {
            (i, j): same if i == j else diff for i, j in product((-1, 1), repeat=2)
        }
        assert law(c, t) == law(c, 1) == law(b, 1)
    assert [sum(n for (i, j), n in law(b, t).items() if i == j) for t in (2, 3)] == [
        56,
        48,
    ]
    print(
        lab["mount"],
        shots[0]["receiver"],
        "B varies while the fixed exterior and C agree",
    )


def derivatives():
    # The private slope is log2(ratio)/24. The local slope is log2(odds)/12.
    def ratio(t):
        return F((5 - t) ** 2, t * (t + 3))

    def odds(t):
        return F(9 - t, 3 + t)

    assert (ratio(1), odds(1)) == (4, 2)
    assert ratio(F(25, 13)) == odds(3) == 1
    # Second derivatives in units of 1/(96 ln 2).
    assert -4 * (F(2, 4) + 1 + F(1, 4)) == -7
    assert -8 * (F(1, 8) + F(1, 4)) == -3
    assert F(9 - F(25, 13), 12) == F(23, 39)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    labs = get(HERE.parents[2] / "books.json.gz", T["REG"]["R"]["DIGEST"])
    shots = get(HERE / "two.json.gz", T["DIGEST"])
    assert len(shots) == 6
    for i, (lab, name) in enumerate(
        zip(labs, ("full4", "choices5", "choices6"), strict=True)
    ):
        verify(lab, shots[2 * i : 2 * i + 2], name)
    derivatives()
