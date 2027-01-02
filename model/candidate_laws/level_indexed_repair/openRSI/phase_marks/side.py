"""Price W's residual clock when a registered report is supplied at readout."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1] / "openwave/anchor_test/full_opening/release"
ISSUES = run_path(str(RELEASE / "early/issues.py"))
S = ISSUES["S"]
W = 35
STARTS = range(25)
EARLY = tuple(f"R{d}" for d in range(6))
PRICES = {
    # b: early minimum, full minimum, full minimum at the early minimum
    1: (11, F(288, 25), F(35, 3)),
    2: (5, F(72, 13), F(17, 3)),
    4: (2, F(18, 7), F(8, 3)),
    6: (1, F(8, 5), F(5, 3)),
    12: (0, F(2, 3), F(2, 3)),
    25: (0, 0, 0),
}


def free_records():
    """Compare W's entire compact word on bids 3 and 7 and the R25 controls."""
    doors, slots, hand, _ = run_path(str(RELEASE.parent / "read.py"))["opening"]()
    assert doors[W] == [22, 38, 28] and slots[W] == [22, 28] and hand[W] == 0
    free, probe = {}, {}
    for folder, digest in S["SIX"]["ARCHIVES"].items():
        raw = decompress((RELEASE / folder / "books.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest
        table, rows = json.loads(raw)
        for flip, n, bid, tick, amount, mark, prep, books in rows:
            if flip or n != 96 or bid not in (3, 7):
                continue
            if (tick, amount) not in ((0, 0), (25, 3)):
                continue
            assert not table[prep[W]]
            word = bytes.fromhex(table[books[W]])
            if amount:
                assert mark == 49 and bid not in probe and word[mark] < 251
                probe[bid] = word
            else:
                assert bid not in free
                free[bid] = word
    cycle = bytes.fromhex("fc f8 fb f9 fc fa fb f8 fc f9 fb fa")
    assert free[3] == free[7] == cycle * 16
    for bid, bits in ((3, (0, 0, 0, 1, 1)), (7, (0, 1, 1, 0, 0))):
        assert probe[bid][:49] == free[bid][:49]
        assert S["company"](probe[bid][49:], 5) == bits
    print("Same free book at W on bids 3 and 7, R25 answers 00011 and 01100")
    return free[3]


def reports(word, rows):
    """Check reports formed strictly before giving W the grant."""
    histories = [word[: 49 + j] for j in STARTS]
    assert len({h[-1] for h in histories}) == 5
    for k in range(2, 50):
        assert all(
            (a[-k:] == b[-k:]) == ((len(b) - len(a)) % 12 == 0)
            for a, b in combinations(histories, 2)
        )
    for j, h in enumerate(histories):
        received = h[-1] >= 251
        receipt = h[-1] if received else h[-2]
        issue = h[-2] if received else h[-1]
        sent = int(not received)
        assert sent == j % 2
        assert 2 * (252 - receipt) + sent == j % 4
        # At R25 the last outgoing door is 2, at I25 it is 0.
        assert (2 * (issue - 248) + 2 - sent) % 6 == j % 6
        assert len(h) - 49 == j
        assert (receipt, issue) == (252 - (j // 2) % 2, 248 + (j // 2 + sent - 1) % 3)
        assert (h[-2:] in (bytes.fromhex("f9fc"), bytes.fromhex("fcfa"))) == bool(
            rows[j]["R0"]
        )
    print("W's last two contacts recover the residue modulo 12 without the count")


def minimum(rows, names, b, p):
    """Check the equal-report differences and the exact Fourier construction."""
    lags = set()
    answers = {}
    for i, j in combinations(STARTS, 2):
        if i % b == j % b and any(rows[i][q] != rows[j][q] for q in names):
            lags.add((j - i) // b)
    assert set(range(1, p)) <= lags and all(d % p for d in lags)
    for j, q in product(STARTS, names):
        # On this report the spectral phases differ by multiples of 2*pi/p.
        # Two dates give the same ray precisely at equal quotients modulo p.
        key = j % b, (j // b) % p, q
        assert answers.setdefault(key, rows[j][q]) == rows[j][q]
    energies = [F(24 * k, b * p) for k in range(p)]  # pi*hbar/T
    return sum(energies) / p


def prices(names, rows):
    assert len({tuple(r[q] for q in names) for r in rows}) == 25
    for b, expected in PRICES.items():
        n = 24 // b + 1
        p = 12 // b if b != 25 else 1
        early = minimum(rows, EARLY, b, p)
        full = minimum(rows, names, b, n)
        if b == 25:
            joint = full
        else:
            assert n == 2 * p + 1
            # p-ray clock with a 3-turn factor. At fixed report, three times
            # as many Fourier rays are available and the first n are enough.
            assert [3 * k + m for k, m in product(range(p), range(3))] == list(
                range(3 * p)
            )
            assert len({(j % b, (j // b) % (3 * p)) for j in STARTS}) == 25
            joint = early + F(2, 3)
            if p > 1:
                # On report zero the early word admits no nonzero cyclic shift.
                word = [tuple(rows[j][q] for q in EARLY) for j in range(0, 25, b)]
                assert all(word != word[d:] + word[:d] for d in range(1, n))
        assert (early, full, joint) == expected
        assert [k + n * m for m, k in product(range(b), range(n))] == list(range(b * n))
        assert full + 12 * F(b - 1, b) == 12 * F(b * n - 1, b * n)
        print("b, early, full, full at early minimum", b, early, full, joint)


if __name__ == "__main__":
    names, rows = ISSUES["responses"](*ISSUES["books"]())
    reports(free_records(), rows)
    prices(names, rows)
