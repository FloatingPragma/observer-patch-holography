"""Check when a record available before detector selection can help the gate."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GATE = run_path(str(HERE / "read.py"))
QUERY, TURN = GATE["Q"], GATE["TURN"]
POOLS = (*TURN, "T")
SPLITS = (1, 2, 5, 6, 7)
H = (1, -1, -1, 1, 0)


def weights():
    rows = []
    for axis in POOLS:
        pool = Counter((v, x) for bit in (False, True) for v, x in QUERY["enroll"](axis, bit))
        assert set(pool) == set(product(SPLITS, range(8)))
        assert all(pool[v, x] == pool[v, 0] for v, x in pool)
        rows.append([F(8 * pool[v, 0], pool.total()) for v in SPLITS])
    return rows


def rank(rows):
    basis = {}
    for row in rows:
        for i in range(len(row)):
            t = row[i]
            if not t:
                continue
            if i not in basis:
                basis[i] = [x / t for x in row]
                break
            row = [x - t*y for x, y in zip(row, basis[i], strict=True)]
    return len(basis)


def dimensions(rows, settings):
    """One variable per split and first triple for one possible public answer."""
    constraints = []
    for q, y, row in product(settings, range(8), rows[1:]):
        eq = [F(0)] * 40
        for j, v in enumerate(SPLITS):
            eq[8*j + (y ^ (q & v))] = row[j] - rows[0][j]
        constraints.append(eq)
    return 40 - rank(constraints)


def upper(rows, tilt):
    """Maximize over 27 first-payer choices, allowing optimal decoding per axis."""
    scores = {}
    for committed, second in product(range(8), repeat=2):
        if second & ~committed:
            continue
        total = F(0)
        for row, (i, s) in zip(rows[:5], TURN.items(), strict=True):
            query = second | (s & ~committed)
            parity = Counter()
            for v, w, h in zip(SPLITS, row, H, strict=True):
                parity[((i ^ query) & v).bit_count() % 2] += w * (1 + tilt*h)
            assert parity.total() == 1
            total += max(parity.values())
        scores[committed, second] = total / 5
    assert len(scores) == 27
    return max(scores.values())


def product_only():
    """A disclosed first sign survives comparison with just the product."""
    for axis, q in product(POOLS, range(8)):
        pairs = Counter((x & 1, (x ^ (q & v)).bit_count() % 2)
                        for pole in (False, True) for v, x in QUERY["enroll"](axis, pole))
        assert len(pairs) == 4 and len(set(pairs.values())) == 1
    wins = []
    for axis, setting in TURN.items():
        answers = {}
        q = 1 | (setting & 2)
        for pole in (False, True):
            for v, x in QUERY["enroll"](axis, pole):
                answers.setdefault((x & 1, x ^ (q & v)), Counter())[pole] += 1
        wins.append(sum(max(a.values()) for a in answers.values()))
    return wins


def separate_checks():
    """An artificial bit can pass two separate fairness checks and improve the score."""
    axis, ticket, results = Counter(), Counter(), {}
    for i, setting in TURN.items():
        answers = {}
        for pole in (0, 1):
            for v, x in QUERY["enroll"](i, bool(pole)):
                y = x ^ ((setting & 2) & v)  # two first members already committed
                for toss in (0, 1):
                    mask = toss if i == 0 else int(i in (1, 2))
                    bit = (x & 1) ^ int(v == 5) ^ mask
                    axis[i] += (-1)**bit
                    ticket[v, x, pole] += (-1)**bit
                    answers.setdefault((y, bit), Counter())[pole] += 1
        assert sum(a.total() for a in answers.values()) == 128
        results[i] = sum(max(a.values()) for a in answers.values())
    assert len(axis) == 5 and not any(axis.values()) and not any(ticket.values())
    return results


def private(lab, books):
    """First receipts at six private readers. No exterior access is assumed."""
    def bit(u):
        b = bytes.fromhex(books[str(u)])[0]
        assert b % 8 >= 3 and b // 8 in (3, 5, 7)
        return int(b // 8 == 7)

    x, y = (sum(bit(cell[side]) << i for i, cell in enumerate(lab["cells"]))
            for side in "uv")
    return x ^ y, x


def triple(lab, books):
    """Read signs in branch order, using only the buyer's first three receipts."""
    outgoing, incoming = lab["chart"][str(lab["root"])]
    seen = {}
    for b in bytes.fromhex(books[str(lab["root"])])[:4]:
        if b % 8 >= 3:
            j = outgoing.index(incoming[b % 8 - 3])
            assert j not in seen and b // 8 in (3, 5, 7)
            seen[j] = int(b // 8 == 7)
    assert set(seen) == {0, 1, 2}
    return sum(t << j for j, t in seen.items())


def score(lab, completed):
    """Combine two archived protocols by a hypothetical early disclosure."""
    ordinary = lab["records"]
    late = GATE["witnessed"](lab, completed)
    contrast = dict(zip(SPLITS, H, strict=True))
    for v, x, q in product(SPLITS, range(8), range(8)):
        books = ordinary[f"{v}{x}0{q}"]
        assert private(lab, books) == (v, x)
        assert triple(lab, books) == x ^ (q & v)
    for (v, x, s), result in late.items():
        books = completed["records"][f"{v}{x}{s}"]
        assert private(lab, books) == (v, x)
        assert result in (-1, 1)

    successes = []
    for negative in (False, True):
        for i, s in TURN.items():
            won = 0
            for v, x in QUERY["enroll"](i, negative):
                # If the first triple is disclosed, the buyer can combine
                # it with the answer to query 7 to recover the split.
                all_second = ordinary[f"{v}{x}07"]
                opening, first = private(lab, all_second)
                split = first ^ triple(lab, all_second)
                assert ((first ^ (i & split)).bit_count() % 2) == negative

                # Two equal weights implement a fair choice only on split 7.
                for coin in (-1, 1):
                    if (contrast[opening] or coin) == 1:
                        answer = late[v, x, s]
                    else:
                        value = triple(lab, ordinary[f"{v}{x}0{s}"])
                        answer = (-1) ** (value.bit_count() + int(s in (1, 2)))
                    won += answer == (-1) ** negative
            successes.append(won)
    return tuple(successes)


def check():
    rows = weights()
    assert product_only() == [64, 64, 64, 40, 48]
    assert separate_checks() == {0: 128, 1: 96, 2: 128, 4: 112, 7: 112}
    assert rank(rows[:5]) == 4 and rank(rows) == 5
    assert [sum(t*h for t, h in zip(row, H)) for row in rows] == [0]*5 + [-F(3, 8)]
    assert dimensions(rows, [0]) == 8
    assert dimensions(rows, [0, 7]) == 1
    assert dimensions(rows[:5], [0, 1, 7]) == 3
    assert dimensions(rows[:5], [0, 1, 2, 4]) == 2
    assert upper(rows, 0) == F(33, 40)
    assert upper(rows, 1) == upper(rows, -1) == F(9, 10)
    raw = decompress((HERE.parent / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == GATE["R"]["DIGEST"]
    data = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == GATE["DIGEST"]
    counts = [score(a, b) for a, b in zip(json.loads(raw), json.loads(data), strict=True)]
    assert len(counts) == 3 and counts[0] == counts[1] == counts[2]
    assert sum(counts[0]) == 576
    return counts[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
