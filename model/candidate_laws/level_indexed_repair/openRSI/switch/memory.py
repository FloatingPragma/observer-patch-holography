"""Distinguish histories using only the preceding seven receipts at N."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "paths.py"))
R, P, C = T["R"], T["P"], T["C"]
CLOCK, N, GRID = T["CLOCK"], T["N"], P["GRID"]


def table():
    """Exhaust the sixteen allowed programs on each cut and both incoming tails."""
    graph = R["LAB"]["read"]("books.json.gz")["5/1"]["chart"][str(N)]
    doors = [
        tuple(side.index(v) + 3 * j for v in R["LAB"]["CREW"][1:])
        for j, side in enumerate(graph)
    ]
    follow = R["TEST"]["follow"]
    tails = defaultdict(set)
    commands = {}
    for s, d, e in product(R["CUTS"], R["SITES"], R["SITES"]):
        mid, first = follow(s, "".join(u + "NNNNNN" for u in (d, e, e)), *doors)
        end = R["BY_READING"][R["reading"](mid)]
        (last,) = (
            w
            for corr in R["ADJUST"]
            for target, w in [follow(mid, corr, *doors)]
            if target == end
        )
        word = first + last
        pre = R["prefix"](word, 14)
        tail = word[len(pre) :]
        assert tail and all(c < 3 for c in tail)
        x = R["reading"](end)
        tails[x].add(tail)
        commands[R["reading"](s), d + e] = pre, (x, int(len(tail) > 1))
    assert len(tails) == 9 and all(
        len(v) == 2 and min(map(len, v)) == 1 for v in tails.values()
    )
    result = {}
    for x in GRID:
        for h in tails[x]:
            for p in P["PAIR"]:
                part, out = commands[x, p]
                result[(x, int(len(h) > 1)), p] = h + part, out
    assert len(result) == 288
    return result


def decoder(rows):
    six, seven = defaultdict(set), defaultdict(set)
    for word, out in rows.values():
        six[R["prefix"](word, 6)].add(out)
        seven[R["prefix"](word, 7)].add(out)
    assert Counter(map(len, six.values())) == {1: 171, 2: 21, 3: 9}
    assert len(seven) == 240 and all(len(z) == 1 for z in seven.values())
    code = {w: next(iter(z)) for w, z in seven.items()}
    assert {w: x for w, (x, _) in code.items()} == {
        w: R["reading"](s) for w, s in R["table"]().items()
    }
    return code


def output_counts(rows, measure):
    return Counter((measure(w), key) for (key, _), (w, _) in rows.items())


def witness(counts):
    cells = defaultdict(set)
    for out, key in counts:
        cells[out].add(key)
    left = set().union(*cells.values())
    rounds = []
    while left:
        singles = {next(iter(col)) for v in cells.values() if len(col := left & v) == 1}
        if not singles:
            break
        rounds.append(len(singles))
        left -= singles
    return len(cells), tuple(rounds), len(left)


def comparisons(rows):
    assert witness(output_counts(rows, lambda w: R["prefix"](w, 1))) == (39, (12, 6), 0)
    assert witness(output_counts(rows, lambda w: R["prefix"](w, 2))) == (54, (18,), 0)
    assert witness(output_counts(rows, lambda w: w[:5])) == (42, (15, 3), 0)
    incoming = defaultdict(set)
    phase = defaultdict(set)
    for ((x, b), p), (w, result) in rows.items():
        incoming[x, p].add((bytes(c for c in w if c >= 3), result))
        phase[x, b].add(len(R["prefix"](w, 1)) - 1)
    assert all(len(v) == 1 for v in incoming.values())
    assert len({x for (x, p) in incoming}) == 9
    supports = defaultdict(set)
    for (x, _), v in incoming.items():
        (item,) = v
        supports[item[0]].add(x)
    assert len(supports) == 74
    assert {next(iter(v)) for v in supports.values() if len(v) == 1} == set(GRID)
    for x in GRID:
        assert max(phase[x, 0]) < min(phase[x, 1])
        assert (phase[x, 0], phase[x, 1]) == (
            ({1, 2, 3}, {5, 6, 7})
            if x in ((0, 0), (1, 0), (2, 2))
            else ({1, 2}, {3, 4})
            if x in ((0, 1), (1, 1), (2, 0))
            else ({1, 2}, {4, 5})
        )
    split = defaultdict(set)
    misses = {}
    for p in P["PAIR"]:
        frozen = [w for (_, q), (w, _) in rows.items() if p == q]
        assert len({R["prefix"](w, 1) for w in frozen}) == 15
        assert len({R["prefix"](w, 2) for w in frozen}) == 18
        # Fixing the PREVIOUS command and the terminal pair fixes the bit.
        assert len({rows[(x, 0), p][1][0] for x in GRID}) == 9
        misses[p] = {
            x for x in GRID if rows[(x, 0), p][0][:2] == rows[(x, 1), p][0][:2]
        }
        assert len(misses[p]) == (3 if p.startswith("N") else 1)
        for a in GRID:
            x, b = rows[(a, 0), p][1]
            split[a, x].add(b)
    assert misses["WN"] == {(0, 2)} and misses["PN"] == {(2, 1)}
    assert Counter(map(len, split.values())) == {1: 63, 2: 18}
    for p, b in (("WP", 0), ("PZ", 0), ("ZW", 1)):
        assert rows[((0, 1), 0), p][1] == ((0, 0), b)
        w, target = rows[((0, 0), b), "NN"]
        assert target == ((0, 0), 0)
        assert tuple(w[:2]) == ((2, 0) if b else (0, 1))
    return phase


def read_n(word, code):
    begin = ticks = 0
    labels = []
    for j, c in enumerate(word):
        if c < 3:
            continue
        ticks += 1
        if (ticks - 1) % 14 == 7:
            key = code[word[begin : j + 1]]
        if (ticks - 1) % 14 == 0:
            if ticks > 1:
                labels.append((key, word[begin : j + 1]))
            begin = j + 1
    assert ticks == 1 + len(labels) * 14
    return labels


def audit(data, lab, calibration, rows, code, phase, weights, commands):
    local = read_n(bytes.fromhex(data["words"][str(N)]), code)
    # The terminal x and y labels below come from the three leaves.
    leaves = T["windows"](calibration, lab, data)
    observed = Counter()
    for (((x, bit), _), (target, word)), (_, x_leaf, y_leaf, _, first, _, _) in zip(
        pairwise(local), leaves, strict=True
    ):
        assert (x, target[0]) == (x_leaf, y_leaf)
        assert len(first) - 1 in phase[x, bit]
        observed[(x, bit), word, target] += 1
    draws = sum(weights.values())
    assert len(leaves) == 9 * draws**2
    starts = Counter()
    for x, p in product(GRID, P["PAIR"]):
        _, s = rows[(x, 0), p]
        assert s == rows[(x, 1), p][1]
        starts[s] += weights[p]
    # Predict conditional frequencies before using any ticket in the two test books.
    expected = Counter()
    for (s, p), (w, out) in rows.items():
        expected[s, w, out] += starts[s] * weights[p]
    assert observed == expected
    assert len(starts) == 18 and all(starts[x, 0] + starts[x, 1] == draws for x in GRID)
    # Exclusive outcomes for the first two new receipts.
    support = defaultdict(set)
    for s, w, _ in observed:
        support[R["prefix"](w, 2)].add(s)
    masses = Counter()
    for (s, w, _), n in observed.items():
        if len(support[R["prefix"](w, 2)]) == 1:
            masses[s] += F(n, starts[s] * draws)
    assert Counter(masses.values()) == {F(1, 2): 9, F(3, 4): 9}
    assert sum(1 / p for p in masses.values()) == 30
    split = starts[(0, 0), 1] * draws
    assert split == (192 if draws == 48 else 32)
    # Separate audit. Open the controller list only after the blind scores.
    joint = Counter()
    for (((x, bit), _), (target, word)), (p, q), (a, *_) in zip(
        pairwise(local), pairwise(commands), leaves, strict=True
    ):
        assert rows[(a, 0), p][1] == (x, bit)
        assert rows[(x, bit), q] == (word, target)
        joint[x, p, q] += 1
    assert joint == Counter(
        {
            (x, p, q): weights[p] * weights[q]
            for x, p, q in product(GRID, P["PAIR"], P["PAIR"])
        }
    )
    print(
        len(leaves),
        "windows, (0,0) long",
        split,
        "of",
        draws**2,
        "exclusive mass",
        Counter(masses.values()),
        flush=True,
    )


def main():
    rows = table()
    code = decoder(rows)
    phase = comparisons(rows)
    R["panel"]()
    short = json.loads(decompress((CLOCK / "records.json.gz").read_bytes()))
    raw = decompress((CLOCK / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == C["LATER"]
    labs = R["LAB"]["read"]("books.json.gz")
    assert set(labs) == {"5/1", "6/-1"}
    for weights, books in (
        (dict.fromkeys(P["PAIR"], 1), json.loads(raw)),
        (P["WEIGHTS"], P["load"]()),
    ):
        for mount, lab in labs.items():
            print(mount, end=" ")
            audit(
                books[mount],
                lab,
                short[mount],
                rows,
                code,
                phase,
                weights,
                books["pairs"],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
