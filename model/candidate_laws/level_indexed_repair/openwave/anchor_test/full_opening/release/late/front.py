"""Read two marks at W before predicting its next intake. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "read.py"))
R = L["C"]["R"]
P = run_path(str(HERE / "paid.py"))
W = 35
DIGEST = "80403236aa5fa293cd883eccea52f5030c5fdb6e4099f787cd1e5267a4e8bc6d"


def archive():
    raw = decompress((HERE / "front.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    table, rows = json.loads(raw)
    table = list(map(bytes.fromhex, table))
    data = {}
    for f, k, t, a, b, c, initial, cuts, prep, words, held, marks in rows:
        key = f, k, t, a, b, c
        assert key not in data and initial == [104, 100, 77, 54]
        data[key] = (
            cuts,
            [table[i] for i in prep],
            [table[i] for i in words],
            held,
            marks,
        )
    assert set(data) == set(
        product((0, 1), (0, 1, 4), (39, 40), (0, 1), (0, 1), (0, 1))
    )
    return data


def block(flip):
    base = R["BASE"]
    doors, order, hand, _ = base["opening"]()
    slots = [row[::-1] for row in order] if flip else order
    h, runs, _ = base["run"](doors, slots, hand, (25, 3))
    setup = list(map(bytes.fromhex, R["pages"](runs)))
    # The service checker tests donor saturation at every earlier visit.
    _, pages, _, snaps = R["service"](
        h, runs[-1][0], doors, slots, (96, 96), 0, 0, (82, 96)
    )
    (d, p, lo), (e, q, hi) = snaps
    assert d == e and [x - y for x, y in zip(p, q, strict=True)] == [6, 6] + [0] * 36
    prefix, extra = [], []
    for u, raw in enumerate(pages):
        w = bytes.fromhex(raw)
        prefix.append(w[: lo[u]])
        extra.append(w[lo[u] : hi[u]])
    assert all(
        (op >= 251) == (j % 2 == 0)
        for word in (prefix[W], extra[W])
        for j, op in enumerate(word)
    )
    assert P["credits"](prefix[W]) == 30
    assert [P["credits"](extra[u]) for u in (0, 1, 22, W)] == [15, 15, 9, 6]
    assert extra[W].count(P["P"]["sent"](W, 22)) == 2
    assert [len(w) - P["credits"](w) for w in extra[:2]] == [21, 21]
    assert doors[22] == [21, W, 13] and doors[28] == [15, W, 31]
    return slots, setup, prefix, extra


def truncate(words, cut):
    return [w[:n] for w, n in zip(words, cut, strict=True)]


def forecast(pair, c):
    first, last = pair
    jump = last - first
    assert jump in (0, 3)
    return (jump // 3) ^ c


def check():
    data = archive()
    old = L["archive"]() | L["crossings"]()
    outcomes = Counter()
    for f in (False, True):
        slots, setup, prefix, extra = block(f)
        for (flip, k, t, a, b, c), (cuts, prep, words, held, marks) in data.items():
            if f != flip:
                continue
            assert prep == setup
            if k == 0 and c == 0:
                ref = old[f, 2 * (t - 25), a, b]
                assert (prep, words, cuts[:3]) == ref[:3]
            base, _, books, _, _ = data[f, 0, t, a, b, c]
            for u, w in enumerate(books):
                assert w.startswith(prefix[u])
                n = len(prefix[u])
                assert words[u] == w[:n] + extra[u] * k + w[n:]
                assert all(
                    y[u] == x[u] + len(extra[u]) * k
                    for x, y in zip(base, cuts, strict=True)
                )
            shift = 6 * k
            assert P["credits"](words[W][: cuts[0][W]]) == t + shift
            for u in (0, 1):
                v = words[u][: cuts[u + 1][u]]
                assert len(v) - P["credits"](v) == 300 + 21 * k
            past = truncate(words, cuts[-1])
            assert len(past[W]) == 179 + 12 * k and P["credits"](past[W]) == 88 + shift
            assert past[W][-2:] == bytes(
                [P["P"]["received"](f, 22, W), P["P"]["sent"](W, 22)]
            )
            assert past[W].count(past[W][-1]) == 31 + 2 * k
            w = past[22]
            assert len(w) == 266 + 18 * k and P["credits"](w) == 134 + 9 * k
            assert w.count(P["P"]["received"](f, W, 22)) == 31 + 2 * k
            assert w[-2:] == bytes(
                sorted(P["P"]["received"](f, u, 22) for u in (W, 21))
            )
            assert w[-3] == 249  # slot 2 comes next
            # Compare the complete prefixes before giving c, not just W's last mark.
            control, _, control_words, _, control_marks = data[f, k, t, a, b, 0]
            assert control == cuts and truncate(control_words, cuts[-1]) == past
            assert marks[: 88 + shift] == control_marks[: 88 + shift]
            other = data[f, k, t, 0, 0, 0]
            assert w == other[2][22][: other[0][-1][22]]
            assert (w[117 + 18 * k] >= 251) == (t == 39)
            assert (
                held == 321 + 15 * k + a
            )  # internal diagnostic, excluded from forecast
            pair = marks[86 + shift : 88 + shift]
            prediction = forecast(pair, c)
            assert pair == [319 + 15 * k, 319 + 15 * k + 3 * a]
            # Reconstruct from matched payments, with all later entries removed.
            for mark, end in zip(pair, (176 + 12 * k, 178 + 12 * k), strict=True):
                history = P["past"](f, past, end)
                assert mark == 104 + P["credits"](history[0])
                assert len(history[0]) > len(prefix[0]) + len(extra[0]) * k
            payers, groups = R["decode"]([page.hex() for page in words], slots, W)
            assert len(marks) == len(payers)
            assert groups[shift] == 1
            x = int(groups[44 + shift] == 1)
            assert x == int(t == 39)
            i = 88 + shift
            # R88 closes before R89. Read the entire new group in priority order.
            y = int(groups[i] == 1)
            actual = payers[i : i + groups[i]]
            expected = {(0, 0): {22, 28}, (1, 1): {22, 28}, (0, 1): {22}, (1, 0): {28}}
            assert actual == tuple(u for u in slots[W] if u in expected[a, c])
            assert prediction == y == a ^ c
            outcomes[f, k, b, x, a, c, y] += 1
    assert len(outcomes) == 96
    print(
        "W predictions verified",
        sum(outcomes.values()),
        "paired reversals",
        len(outcomes) // 2,
    )
    return outcomes


def laws(rows):
    """Score the same programs with different launch weights, using rational arithmetic."""
    half = F(1, 2)
    for f, k, b in product((0, 1), (0, 1, 4), (0, 1)):
        runs = [(x, a, c, y) for g, j, d, x, a, c, y in rows if (g, j, d) == (f, k, b)]
        assert len(runs) == 8
        # All four policies using only the two possible local signed books.
        for rule in product((0, 1), repeat=2):
            selected = [(x, y) for x, a, c, y in runs if c == rule[x]]
            assert Counter(selected) == Counter(product((0, 1), repeat=2))
        # Every conditional coin in this grid is an external design.
        for g00, g01, g10, g11 in product((0, half, 1), repeat=4):
            g = ((g00, g01), (g10, g11))
            probs = {
                (x, a, c): F(g[x][a] if c else 1 - g[x][a]) / 4 for x, a, c, y in runs
            }
            joint = sum(probs[x, a, c] for x, a, c, y in runs if x * y)
            assert joint == F(1 + g10 - g11) / 4
            assert abs(joint - F(1, 4)) == abs(F(g10 - g11)) / 4
        for j in range(9):
            theta = F(j, 8)
            # Probability of the even-parity class is theta.
            p = {(x, a, c): (theta if x == y else 1 - theta) / 4 for x, a, c, y in runs}
            for i, col in combinations(range(3), 2):
                table = Counter()
                for row, weight in p.items():
                    table[row[i], row[col]] += weight
                assert len(table) == 4 and set(table.values()) == {F(1, 4)}
            assert sum(p[x, a, c] for x, a, c, y in runs if y) == half
            assert sum(p[x, a, c] for x, a, c, y in runs if x * y) == theta / 2
    print("All 12 panels verified. Pairwise fair inputs admit J from 0 to 1/2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    laws(check())
