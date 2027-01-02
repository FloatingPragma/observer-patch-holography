"""U's archived reports and the exact examples in PAIR_ERRORS.md."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

LAB = (
    Path(__file__).resolve().parents[2]
    / "experiments/collective_current/phase_transport/half_rate/independent_time"
)
DIGEST = "6aff6b09db28cd83dc5934d44e68016b488ef06061f62538658e5086f798d01c"
POINTS = tuple(product(range(2), repeat=2))
OPENINGS = dict(zip(("54", "3", "14", "1"), POINTS, strict=True))
WORDS = ("GGGG", "GGGT")


def answer(word, i):
    x, y = i
    return (1 - x, 1 - y) if word == "GGGG" else (x ^ y, 1 - x)


def check_pairs(reports):
    """Index both distributions by opening using the measured output bijection."""
    s = {(x, y): (1 - 2 * x, 1 - 2 * y, 1 - 2 * (x ^ y)) for x, y in POINTS}
    gram = {
        (i, j): sum(a * b for a, b in zip(s[i], s[j], strict=True))
        for i in POINTS
        for j in POINTS
    }
    assert all(v == (3 if i == j else -1) for (i, j), v in gram.items())
    fixed = []
    for i, j in combinations(POINTS, 2):
        target = [F(int(k in (i, j)), 2) for k in POINTS]
        edge = [F((gram[i, k] - gram[j, k]) ** 2, 32) for k in POINTS]
        mixed = [F(gram[i, k] ** 2 + gram[j, k] ** 2, 24) for k in POINTS]
        assert edge == target and sum(mixed) == 1
        delta = {k: p - q for k, p, q in zip(POINTS, mixed, target, strict=True)}
        assert sum(map(abs, delta.values())) / 2 == F(1, 6)
        assert sum(delta[k] for k in POINTS if k not in (i, j)) == F(1, 6)
        for word, bit in (("GGGG", 0), ("GGGG", 1), ("GGGT", 0)):
            values = {k: reports[word][k][bit] for k in POINTS}
            constant = values[i] == values[j]
            error = abs(sum(delta[k] * values[k] for k in POINTS))
            assert error == (F(1, 6) if constant else 0)
            if constant:
                fixed.append((word, bit, values[i]))
    assert len(set(fixed)) == len(fixed) == 6


def check_books():
    reader = run_path(str(LAB / "sign_test.py"))
    raw = decompress((LAB / "sign_test.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST == reader["DIGEST"]
    panels = json.loads(raw)
    assert len(panels) == 6 and panels.keys() == reader["DATA"].keys()
    for key, panel in panels.items():
        level, _, flip = map(int, key.split("/"))
        chart, at = reader["M"]["LAB"]["layout"](level, flip)
        priority = chart[at[2034]][1]
        analyze = reader["M"]["BASE"]["analyze"]
        assert panel.keys() == OPENINGS.keys()
        reports = {word: {} for word in WORDS}
        for idx, i in OPENINGS.items():
            a, b = (panel[idx][word] for word in WORDS)
            assert reader["prefix"](a) == reader["prefix"](b)
            for word, row in zip(WORDS, (a, b), strict=True):
                book = bytes.fromhex(row[3])
                bits = analyze(book, priority, at[2039], at[2045], at[1941], 6)
                assert bits == answer(word, i)
                reports[word][i] = bits
        assert all(set(rows.values()) == set(POINTS) for rows in reports.values())
        check_pairs(reports)
    print("6 mounts, 24 matched GG prefixes, 48 paths, 96 bits, 72 pair tables")
    print("Primitive pairs exact. Mixed tetrahedron worst joint and bit errors 1/6.")


def check_partner():
    """The joint distribution is affine between the two endpoint protocols."""
    for loss in (F(0), F(1, 12), F(1, 6)):
        channel = {}
        for i, j in product(POINTS, repeat=2):
            if i == j:
                continue
            p = dict.fromkeys(POINTS, F(0))
            for omitted in POINTS:
                if i != omitted:
                    p[i] += F(1, 4)
                else:
                    for k in POINTS:
                        if k != i:
                            p[k] += (1 - 4 * loss if k == j else 2 * loss) / 4
            assert sum(p.values()) == 1 and p[i] == F(3, 4)
            assert sum(p[k] for k in POINTS if k not in (i, j)) == loss
            channel[i, j] = p
        best = F(0)
        for i, k in product(POINTS, repeat=2):
            post = {j: channel[i, j][k] for j in POINTS if j != i}
            total = sum(post.values())
            if i == k:
                assert all(m == total / 3 for m in post.values())
            else:
                assert post[k] == max(post.values()) == total * (1 - 4 * loss)
                assert all(m == total * 2 * loss for j, m in post.items() if j != k)
            best += max(post.values()) / 12
        for i, j in combinations(POINTS, 2):
            tv = (
                sum(
                    abs(channel[i, j][k] + channel[j, i][k] - int(k in (i, j)))
                    for k in POINTS
                )
                / 4
            )
            assert tv == loss
        assert best == F(1, 2) - loss
    print("Partner guess exact at leakage 0, 1/12 and 1/6.")


def check_seed():
    """Sum probabilities as (a + b sqrt(3))/16 over four shared translations."""
    left, right = (0, 1), (1, 0)
    for word, i in product(WORDS, POINTS):
        noise = {mask: [0, 0] for mask in POINTS}
        for a, b in POINTS:
            x, y = i[0] ^ a, i[1] ^ b
            u = (x, y) if word == "GGGG" else (x ^ y, x)
            if u == (0, 0):
                noise[u][0] += 4
                continue
            # Squared trine overlaps are 1 on the diagonal and 1/4 elsewhere.
            contrast = int(u == left) - int(u == right)
            for guess, coefficient in ((left, contrast), (right, -contrast)):
                mask = (u[0] ^ guess[0], u[1] ^ guess[1])
                noise[mask][0] += 2
                noise[mask][1] += coefficient
        assert noise == {(0, 0): [8, 2], left: [2, 0], right: [2, 0], (1, 1): [4, -2]}
        # For pairs differing by 11 the two one-bit flips leak. For any
        # other pair leakage equals the error of the unchanged bit.
        for bit in range(2):
            errors = [v for mask, v in noise.items() if mask[bit]]
            a, b = map(sum, zip(*errors, strict=True))
            assert (a, b) == (6, -2) and (6 * a - 16) ** 2 < 3 * (6 * b) ** 2
    print("Shared seed. Each bit (3-sqrt(3))/8 < 1/6. Worst joint error 1/4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_books()
    check_seed()
    check_partner()
