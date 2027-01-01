"""Compare local receipt phases at both ends of a four-reader tour."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "cut_entropy.py"))
E = T["E"]
R = E["R"]
A, B, C, D = range(4)
EXPECTED = {
    # (site C, index of U) -> class 00 counts in U's five-entry phase.
    (33, A): (1, 1, 1),
    (33, C): (1, 0, 2),
    (5, A): (0, 1, 2),
    (5, C): (2, 1, 0),
    (138, A): (1, 1, 1),
    (138, C): (0, 1, 2),
}


def counts(doors, words, n):
    """Read each prefix immediately before a new P receipt at A."""
    taken = [0] * 4
    cuts = []
    for _ in range(n):
        cuts.append(tuple(taken))
        payer, v = R["P"], A
        while v in range(4):
            i = 2 * taken[v]
            incoming, door = words[v][i : i + 2]
            assert incoming == 4 + payer and 0 <= door < 3
            taken[v] += 1
            payer, v = v, doors[v][door]
    assert [2 * k for k in taken] == list(map(len, words))
    return cuts


def coefficients(phases, rates):
    """Coefficient of log(size) in 55 H', grouping equal census frequencies."""
    assert len(phases) == len(rates) == 55 and sum(rates) == 0
    sizes = Counter(phases)
    coeff = Counter()
    for phase, rate in zip(phases, rates, strict=True):
        coeff[sizes[phase]] -= rate
    return coeff


def responses(tour, phases, m, w):
    """One fixed-volume direction and a basis for all class redistributions."""
    baseline = E["probabilities"](E["census"](tour, lambda _: 1))
    assert E["geometry"](baseline) == (3, F(8, 3))
    assert baseline["volume"] == F(3, 55)
    hidden = [h for h, _ in tour]
    flags = E["flags"]
    patterns = sorted(set(hidden), key=flags)
    assert len(patterns) == 10
    base = {h: flags(h)[0] - F(21, 16) * flags(h)[1] for h in patterns}
    moves = []
    for _, group in groupby(patterns, flags):
        first, *rest = group
        moves.extend(Counter({h: 1, first: -1}) for h in rest)
    assert len(moves) == 6
    split = Counter({(False, False, 0): 1, (False, False, 1): -1})
    assert (m[1] == m[2]) == (m == (1, 1, 1))
    assert all(split[h] == 0 for h in patterns if h[2] is None)
    moves.append(split)  # Vary only the two collector rates, preserving D paying W.
    for step in [None] + moves:
        direction = base if step is None else step
        scale = int(step is None)
        s = E["census"](tour, direction.__getitem__)
        assert s["N"] == s["volume"] == 0
        assert s["bw"] == 3 * scale and s["ub"] == -F(21, 8) * scale
        assert s["UB"] == -F(21, 4) * scale
        if step is not None:
            assert all(
                value == 0 for key, value in s.items() if not isinstance(key, tuple)
            )
        rates = [direction[h] for h in hidden]
        q = sum(
            n * direction[False, d is None, d]
            for n, d in zip(m, (None, 0, 1), strict=True)
        )
        # q=0 also in the base direction since X=Z=0 there.
        assert coefficients(phases[w], rates) == {8: 6 * scale, 5: -6 * scale}
        assert coefficients(phases[2 - w], rates) == {
            7: -F(21, 4) * scale,
            4: F(21, 8) * scale + q,
            5: F(21, 8) * scale - q,
        }
        # Check actual two-sided positive changes for the basis examples.
        for a in (F(23, 8), F(25, 8)):
            c = (56 / (3 * a - 1) + 1) / 3

            def weight(h):
                x, z = flags(h)
                return (a - 2) ** x * (3 * (c - 2) / 2) ** z + (a - 3) * (
                    step[h] if step else 0
                )

            assert all(weight(h) > 0 for h in patterns)
            law = E["probabilities"](E["census"](tour, weight))
            assert E["geometry"](law) == (a, c) and law["volume"] == F(3, 55)


def check(row):
    w, doors, words, n, overlaps = R["replay"](row)
    assert not overlaps
    u = 2 - w
    states = R["trips"](doors, words, n)
    cuts = counts(doors, words, n)
    assert n >= 192 and states[81:137] == states[136:192]
    turns = (63 if u == A else 72, 9)
    for i in range(81, 137):
        assert tuple(cuts[i + 55][v] - cuts[i][v] for v in (A, C)) == turns
    assert gcd(*turns) == 9
    key = row["sites"][-2], u
    for start in (81, 136):
        indices = range(start, start + 55)
        tour = [E["sample"](states[i], doors, w) for i in indices]
        assert len(set(tour)) == 55
        phases = {}
        for v in (u, w):
            full = [cuts[i][v] for i in indices]
            assert len(set(full)) == (55 if v == A else (9 if v == w else 10))
            phases[v] = [k % 9 for k in full]
            for i, k in zip(indices, full, strict=True):
                assert k > 0 and states[i][v] == (row["first"][v - 4] + k - 1) % 3
        # W's phase and the joint pair give the same partition on this tour.
        assert Counter(Counter(phases[w]).values()) == {8: 5, 5: 3}
        pairs = [(states[i][w], states[i][D]) for i in indices]
        assert len(set(pairs)) == len(set(zip(pairs, phases[w], strict=True))) == 8
        sizes = Counter(phases[u])
        assert Counter(sizes.values()) == {7: 6, 4: 2, 5: 1}
        five = Counter()
        for phase, (h, events) in zip(phases[u], tour, strict=True):
            assert ("UB" in events) == (sizes[phase] < 7)
            if sizes[phase] == 5:
                five[E["flags"](h), h[2]] += 1
        assert five[(0, 1), 0] == five[(0, 1), 1] == 1
        m = tuple(five[(0, 0), d] for d in (None, 0, 1))
        assert m == EXPECTED[key]
        responses(tour, phases, m, w)
    return key


def bounds():
    log_bounds = T["log_bounds"]
    w0, w1 = (6 * x for x in log_bounds(F(8, 5)))
    b0, b1 = (F(21, 8) * x for x in log_bounds(F(49, 20)))
    l0, l1 = log_bounds(F(5, 4))
    z = F(141421356237, 10**11)
    zz = z + F(1, 10**11)
    assert z * z < 2 < zz * zz
    r0, r1 = F(21, 32) * z, F(21, 32) * zz
    lo, hi = (w0 / r1 - b1) / l1, (w1 / r0 - b0) / l0
    assert F(30757386, 10**7) < lo < hi < F(30757387, 10**7)
    lower, upper = (w0 - r1 * b1) / (55 * (1 + r1)), (w1 - r0 * b0) / (55 * (1 + r0))
    assert F(6006629, 10**9) < lower < upper < F(6006630, 10**9)
    print("Required redistribution", float(lo), float(hi))
    print("Best maximum residual on balanced rows", float(lower), float(upper))


def main():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    checked = Counter(check(row) for row in json.loads(raw) if row["funds"] == 5400)
    assert checked == dict.fromkeys(EXPECTED, 2)
    assert tuple(
        a + b for a, b in zip(EXPECTED[5, A], EXPECTED[5, C], strict=True)
    ) == (2, 2, 2)
    print("12 books, 24 tours. Modulo nine phases repeat on all matched cuts.")
    print("Class 00 at U's five-entry phase", EXPECTED)
    bounds()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
