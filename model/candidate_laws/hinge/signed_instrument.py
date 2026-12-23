"""Finite signed-check calculations using only the public Hinge interface.

Exhaust all sign branches and print the checks. No sampler or timing input.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

import numpy as np

from . import memory as m, screen


SIGNS = (1, -1)
HOME = (0, 1, 2, 5)  # helper, data A, data B, flag
READ = (1, 2, 8)  # data A, data B, independent helper
PAULI = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.diag([1, -1]).astype(complex),
}


@lru_cache(None)
def P(word):
    if len(word) == 1:
        return PAULI[word]
    return np.kron(P(word[:-1]), PAULI[word[-1]])


def matrix(counts):
    return sum(n * P(q) for q, n in counts.items())


def basis(graph):
    """Exact Gaussian integer coefficients, bounded far below 2**53."""
    words = ["".join(row) for row in product("IXYZ", repeat=4)]
    active = []
    for word in words:
        sites = [h for h, x in zip(HOME, word) if x != "I"]
        if len(sites) == 1 or (len(sites) == 2 and sites[1] in graph[sites[0]]):
            active.append(word)
    assert len(active) == 39
    pairs = 0
    for a in active:
        k = 4 - a.count("I")
        for w in SIGNS:
            op = k * P("IIII") + w * P(a)
            for q in words:
                observed = 0 * op + matrix(m.check({q: 1}, a, w))
                assert np.array_equal(observed, op @ P(q) @ op.conj().T)
                pairs += 1
    return dict(homes=list(HOME), commands=len(active), records=pairs)


def step(counts, a):
    """Exact positive-weight branches. Retain every possible sign."""
    results = []
    for w in SIGNS:
        p = m.chance(counts, a, w)
        assert 0 <= p <= 1
        out = m.check(counts, a, w)
        if p:
            results.append((w, out, p))
        else:
            assert not out
    assert sum(item[-1] for item in results) == 1
    return results


def given(counts, a, w):
    assert m.chance(counts, a, w) == F(1, 2)
    return m.check(counts, a, w)


def marg(counts, part):
    return {k[part]: n for k, n in counts.items() if k[0] == k[3] == "I"}


def clean(counts):
    den = counts["II"]
    return {key: F(v, den) for key, v in counts.items()}


def block(counts, index, r):
    """No data-dependent selection. Classify helper outcome as flip or stay."""
    total = F()
    data = matrix({z[1:]: n for z, n in counts.items() if z[0] == "I"})
    for u, first, p in step(counts, "XZII" if index == 1 else "XIZI"):
        for v, second, q in step(first, "YIIX"):
            for z, result, s in step(second, "ZIII"):
                flip = z != r
                mass = p * q * s
                assert mass == (F(2, 25) if flip else F(17, 100))
                total += mass
                # Unnormalised tensor identity on the data and flag.
                axis = P("ZII" if index == 1 else "IZI")
                flag = P("IIX")
                if flip:
                    op = u * axis + 1j * r * v * flag
                else:
                    op = 4 * P("III") - 1j * r * u * v * (flag @ axis)
                out = matrix({z[1:]: n for z, n in result.items() if z[0] == "I"})
                assert np.array_equal(out, (16 if flip else 4) * (op @ data @ op.conj().T))
                yield r * u * v, result, mass, flip, (u, v, z)
    assert total == 1


def flag_test():
    """Four spanning single-home preparations at each of two data homes."""
    preparations = [("X", 1), ("Y", 1), ("Z", 1), ("Z", -1)]
    cases = leaves = successes = 0
    bell = {}
    for (a, s), (b, t), r, f in product(preparations, preparations, SIGNS, SIGNS):
        start = given(m.blank(4), "I" + a + "II", s)
        start = given(start, "II" + b + "I", t)
        start = given(given(start, "ZIII", r), "IIIZ", f)
        counts = marg(start, slice(1, 3))
        data = matrix(counts)
        yes = total = F()
        for h1, first, p, hit1, _ in block(start, 1, r):
            if not hit1:
                total += p
                leaves += 1
                continue
            for h2, second, q, hit2, _ in block(first, 2, -r):
                if not hit2:
                    total += p * q
                    leaves += 1
                    continue
                parity = -h1 * h2
                projector = (P("II") + parity * P("ZZ")) / 2
                image = projector @ data @ projector
                seen = False
                for y, out, weight in step(second, "IIIZ"):
                    leaves += 1
                    total += p * q * weight
                    if y != f:
                        continue
                    seen = True
                    successes += 1
                    yes += p * q * weight
                    reduced = marg(out, slice(1, 3))
                    # For this fine history compare its complete unnormalised
                    # output to the ideal instrument, including its probability.
                    den = p * q * weight * counts["II"] * F(625, 4) / reduced["II"]
                    assert np.array_equal(den.numerator * matrix(reduced), den.denominator * image)
                    if a == b == "X":
                        assert s == t == 1
                        assert clean(reduced) == {"II": 1, "XX": 1, "ZZ": parity, "YY": -parity}
                        bell[parity] = reduced
                assert seen or not np.any(image)
        assert total == 1 and yes == F(32, 625)
        cases += 1
    for source in bell.values():
        repeats = {(u, v): p * q for u, first, p in step(source, "XI")
                   for v, _, q in step(first, "IX")}
        assert repeats == {(1, 1): F(1, 2), (-1, -1): F(1, 2)}
    return bell, dict(cases=cases, leaves=leaves, successes=successes,
                      probability=str(yes), repeat_XX_positive_given_parity="1")


def separate_test():
    """Measure two separate sharp Z answers and report only parity."""
    start = given(given(m.blank(2), "XI", 1), "IX", 1)
    totals = defaultdict(F)
    for u, first, p in step(start, "ZI"):
        for v, second, q in step(first, "IZ"):
            for a, third, r in step(second, "XI"):
                for b, _, s in step(third, "IX"):
                    totals[u * v, a * b] += p * q * r * s
    assert len(totals) == 4 and set(totals.values()) == {F(1, 4)}
    return dict(per_parity="1/2", repeat_XX_positive_given_parity="1/2")


def response(counts, parity, x, y, cut):
    """A issues its test after 'cut' of B's four local checks."""
    outcomes = {}

    def ask(k, state, mass, posts, a):
        if k == cut and a is None:
            for reply, after, p in step(state, "ZII" if x == 0 else "XII"):
                ask(k, after, mass*p, posts, reply*parity if x == 0 else reply)
        elif k == 4:
            t, u, s, yraw = posts
            hand = -t*u*s
            b = yraw if hand == y else y * yraw
            outcomes[posts[:3], a, b] = mass
        else:
            if k == 3:
                t, u, s = posts
                question = "IZI" if -t*u*s == y else "IXI"
            else:
                question = ("IIZ", "IYX", "IIY")[k]
            for w, after, p in step(state, question):
                ask(k+1, after, mass*p, posts+(w,), a)

    ask(0, counts, F(1), (), None)
    assert sum(outcomes.values()) == 1
    return outcomes


def correlations(bell):
    checks = branches = 0
    result = {}
    assert set(bell) == set(SIGNS)
    for parity, source in bell.items():
        # The old helper and flag ended as separated Z poles. Attach
        # the unused blank readout helper on screen home 8.
        new = {q + "I": n for q, n in source.items()}
        cells = []
        for x, y in product((0, 1), SIGNS):
            paths = response(new, parity, x, y, 0)
            for cut in range(5):
                assert paths == response(new, parity, x, y, cut)
                checks += 1
                branches += len(paths)
            total = defaultdict(F)
            hands = defaultdict(F)
            for (prefix, a, b), mass in paths.items():
                hands[prefix] += mass
                total[a, b] += mass
            assert len(hands) == 8 and set(hands.values()) == {F(1, 8)}
            corr = F(7, 10) * (1 if x == 0 else y)
            assert all(total[a, b] == (1 + a * b * corr) / 4 for a, b in product(SIGNS, repeat=2))
            cells.append(sum(a * b * prob for (a, b), prob in total.items()))
        chsh = sum(cells[:3]) - cells[3]
        assert chsh == F(14, 5)
        result[str(parity)] = list(map(str, cells))
    return dict(homes=list(READ), comparisons=checks, branches=branches,
                correlations=result, chsh=str(chsh), include_all_after_flag=True)


def run():
    graph = screen.Screen(0).across
    assert set(map(int, graph[0])) == set(HOME[1:])
    assert 8 in graph[2] and 1 not in graph[2] and 1 not in graph[8]
    assert 2 not in graph[1] and 8 not in graph[1]
    exact = basis(graph)
    bell, flag = flag_test()
    control = separate_test()
    chsh = correlations(bell)
    return dict(basis=exact, parity=flag, separate=control, bell=chsh)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(run(), indent=2))
