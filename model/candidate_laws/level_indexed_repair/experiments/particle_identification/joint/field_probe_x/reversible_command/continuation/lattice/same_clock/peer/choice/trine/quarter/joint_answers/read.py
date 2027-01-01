"""Single-history answers and sharp bounds from measured exterior responses."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE.parents[3] / "two_returns/orbit/source/read.py"))
R = SRC["A"]["R"]
Q = R["Q"]
V = run_path(str(HERE / "verify.py"))
ROBUST = run_path(str(HERE / "robust.py"))
DIGEST = "d6060da06c9fc1f231a03b019414ea615f81ff54e1700f941838facd29526176"


def answers(word):
    """Two answers, in receipt order, using only the junction's local word."""
    if [b % 8 >= 3 for b in word] != [True, True, False, True, False]:
        raise ValueError("Expected a completed three-receipt history")
    c = R["observe"](word)
    b = 1 if word[1] // 8 == 3 else -1
    return (c, b) if word[0] // 8 == 3 else (b, c)


def pools():
    """Original calibration census and slow toggles from measured P and F."""
    out = {i: tuple(Q["enroll"](i)) for i in (0, 1, 2, 4, 7, "T")}
    base = SRC["archive"](
        SRC["HERE"].parents[1] / "books.json.gz",
        run_path(str(SRC["HERE"].parents[1] / "read.py"))["DIGEST"],
    )
    labs = SRC["archive"](SRC["HERE"] / "slow.json.gz", SRC["DIGESTS"]["slow"])
    stats = Counter()
    for lab, old in zip(labs, base, strict=True):
        p, h, d, s, x, f, y = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        exterior = SRC["B"]["background"](
            bytes.fromhex(old["runs"]["free"]["words"][str(d)]), chart, d, f
        )
        for key in lab["runs"]:
            ((name, pool),) = SRC["prepare"](lab, key, chart, exterior, stats).items()
            assert Counter(out.setdefault(name, pool)) == Counter(pool)
    assert stats["X"] == 64 and len(out) == 10
    return out


def census(lab, delayed, pool):
    root = str(lab["root"])
    controls, joint, external = Counter(), Counter(), Counter()
    sums = [0] * 8
    fixed, any_page = Counter(), Counter()
    for v, t in pool:
        trial = delayed["trials"][f"{v}{t}"]
        before = bytes.fromhex(trial["before"][root])
        book = bytes.fromhex(trial["after"][root])
        assert before == book[:3]
        assert before[0] // 8 in (3, 7) and before[1] // 8 in (3, 7)
        own = trial["page"] == [int(root), 1]
        assert own == (before[0] // 8 == 3) == (trial["last"] == "u")
        controls[own, trial["page"] is not None] += 1
        joint[answers(book)] += 1
        shots = [bytes.fromhex(lab["records"][f"{v}{t}0{s}"][root]) for s in range(8)]
        c = tuple(map(R["observe"], shots))
        for s in range(8):
            sums[s] += c[s]
        for a, b in ((c[0], -c[0]), (-c[4], c[4]), (-c[7], -c[7])):
            external[a, b] += 1
        # Matched controls on existing direct releases with that same prefix.
        assert shots[0][:3] == shots[4][:3] == before
        fixed[answers(shots[0])] += 1
        b = 1 if before[1] // 8 == 3 else -1
        pair = (c[0], b) if trial["page"] is not None else (b, c[4])
        any_page[pair] += 1
    n = len(pool)
    row = tuple(F(x, n) for x in sums)
    z, m, d = row[0], row[4], row[3]
    assert controls == {
        (True, True): n // 2,
        (False, True): n // 4,
        (False, False): n // 4,
    }
    for a, b in product((-1, 1), repeat=2):
        assert joint[a, b] == n * (2 + a * z + b * m) / 8

    def means(hist):
        return tuple(
            F(sum(pair[j] * w for pair, w in hist.items()), hist.total())
            for j in (0, 1)
        )

    assert means(fixed) == (z / 2, z / 2)
    assert means(any_page) == ((3 * z - 1) / 4, (m + 1) / 4)
    assert z + m + row[7] == -d
    assert means(external) == ((2 * z + d) / 3, (2 * m + d) / 3)
    return row, joint


def certify(rows):
    """Bound the two visibilities using every possible first-payment context."""
    z, m, n = rows[0], rows[4], rows[7]
    p, q = rows["slow2"], rows["slow3"]
    for j in range(8):
        f = -p[j] - q[j]
        g = 2 * (m[j] - n[j]) / 3
        assert f == int(j == 0) - int(j == 3)
        assert g == int(j == 4) - int(j == 7)
        assert abs(f) + abs(g) <= 1
        assert abs(2 * (z[j] - n[j]) / 3) <= 1
        assert abs(2 * (z[j] - m[j]) / 3) <= 1
    assert z[0] == m[4] == n[7] == 1
    assert z[4] == z[7] == m[7] == m[0] == n[0] == n[4] == F(-1, 2)
    # No exterior question realizes this positive effect on the sharp panel.
    # Half its separation in signed means is the difference of probabilities.
    assert max(abs(z[j] - m[j]) / 2 for j in range(8)) == F(3, 4)
    gain = F(4, 7)
    assert 3 * gain**2 == F(48, 49)
    assert gain * ((z[0] - z[4]) - (m[0] - m[4])) / 2 == F(6, 7)
    assert ROBUST["check"](rows)


def check():
    data = SRC["archive"](HERE / "books.json.gz", DIGEST)
    sources = pools()
    old = SRC["A"]["archive"]()
    payments = 0
    rows = {}
    for lab, delayed in zip(old, data, strict=True):
        R["audit"](lab)
        payments += V["verify"](lab, delayed, R)
        for key, pool in sources.items():
            for sign in (1, -1):
                tickets = pool if sign == 1 else SRC["opposite"](pool)
                row, _ = census(lab, delayed, tickets)
                assert row == tuple(sign * v for v in rows.setdefault(key, row))
    assert {k for k, r in rows.items() if r[3]} == {"slow2", "slow3"}
    assert rows["slow2"][3] == rows["slow3"][3] == F(1, 2)
    certify(rows)
    return payments, rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    count, rows = check()
    print(count, "delivered payments,", len(rows), "preparation pairs per mount")
