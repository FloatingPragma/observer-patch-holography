"""Hinge: the 20-home reference word for word, larger screens, the signed check."""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from . import law, memory
from .records import read_words
from .run import run
from .run import targets
from .screen import Screen

REFERENCE = json.loads((Path(__file__).parent / "records" / "reference_20.json").read_text())


def reference_labels(screen):
    home = np.array(REFERENCE["home_of_screen"])
    rings = {frozenset(map(tuple, r)): int(c) for c, r in REFERENCE["rings"].items()}
    corner = np.zeros(12, dtype=int)
    for c in range(12):
        hs, ks = np.nonzero(screen.homes == c)
        corner[c] = rings[frozenset((int(home[h]), int(home[screen.across[h, k]])) for h, k in zip(hs, ks))]
    return home, corner


def as_signs(screen, home, rows):
    value = {(i, j): s for i, j, s in rows}
    signs = np.zeros((20, 3), dtype=np.int8)
    for h in range(20):
        for k in range(3):
            i, j = int(home[h]), int(home[screen.across[h, k]])
            signs[h, k] = value[i, j] if i < j else -value[j, i]
    return signs


@pytest.mark.parametrize("seed", ["321", "881"])
def test_reference_run_word_for_word(seed):
    screen = Screen(0)
    home, corner = reference_labels(screen)
    run = REFERENCE["runs"][seed]
    root = int(np.nonzero(corner == 0)[0][0])
    signs, _, deposits = law.settle(screen, as_signs(screen, home, run["opening"]), root=root, rank=corner)
    assert np.array_equal(signs, as_signs(screen, home, run["settled"]))
    assert [int(deposits[np.argsort(home)[p]]) for p in range(20)] == run["deposits"]
    words = law.start(screen, deposits)
    # The same run executed as published records are: one corner and one home at a time.
    literal_signs, _, literal_deposits = law.settle_one_by_one(
        screen, as_signs(screen, home, run["opening"]), root=root, rank=corner
    )
    assert np.array_equal(literal_signs, signs) and np.array_equal(literal_deposits, deposits)
    arrives_at, sign = law.wiring(screen, signs)
    literal = [int(q) for q in deposits.tolist() for _ in range(3)]
    for t in range(8):
        words = law.step(screen, signs, words)
        literal = law.step_one_by_one(arrives_at, sign, literal)
        for h in range(20):
            for k in range(3):
                g = screen.across[h, k]
                assert int(words[h, k]) == literal[3 * h + k] == run["sent"][f"{home[g]},{home[h]}"][t]


@pytest.mark.parametrize("level", [0, 1, 2, 3])
@pytest.mark.parametrize("rule", ["hinge", "flat"])
def test_every_corner_settles(level, rule):
    screen = Screen(level)
    target = targets(screen, rule)
    for seed in (321, 881, 7):
        first = law.opening(screen, seed)
        assert np.array_equal(first[screen.across, screen.back], -first)
        signs, (h, k), deposits = law.settle(screen, first, target)
        assert np.array_equal(law.votes(screen, signs), target)
        slow = law.settle_one_by_one(screen, first, target)
        assert np.array_equal(slow[0], signs) and np.array_equal(slow[1][0], h) and np.array_equal(slow[1][1], k)
        assert np.array_equal(slow[2], deposits)
        assert len(h) <= screen.n_corners - 1
        assert deposits.sum() == 2 * screen.n_sides + 2 * len(h)


@pytest.mark.parametrize("level", [0, 2])
def test_wave_is_reversible_and_keeps_lane_parity(level):
    screen = Screen(level)
    signs, _, deposits = law.settle(screen, law.opening(screen, 321))
    exact = law.start(screen, deposits)
    words = exact.astype(float)
    power = (words**2).sum()
    for t in range(1, 25):
        exact = law.step(screen, signs, exact)
        words = law.step(screen, signs, words, exact=False)
        assert np.isclose((words**2).sum(), power)
        if t % 2 == 0:
            assert np.all((exact & 1) == (deposits & 1)[:, None])
    # Reversibility: hand every word back across its side and run the same rule.
    def handed_back(w):
        return signs * w[screen.across, screen.back]

    words = law.start(screen, deposits)
    forward = words
    for _ in range(8):
        forward = law.step(screen, signs, forward)
    back = handed_back(forward)
    for _ in range(8):
        back = law.step(screen, signs, back)
    assert np.array_equal(handed_back(back), -words * 9**8)


def test_twenty_homes_have_two_frequencies():
    from .spectrum import operator

    screen = Screen(0)
    signs, _, _ = law.settle(screen, law.opening(screen, 321))
    A = operator(screen, signs).toarray()
    S = -A @ A
    assert np.allclose((S - np.eye(20)) @ (S - 6 * np.eye(20)), 0)
    values = np.sort(np.linalg.eigvalsh(S))
    assert np.allclose(values, [1] * 12 + [6] * 8)


def test_signed_check_numbers():
    side = "XX"
    first = memory.check(memory.blank(2), side, 1)
    assert memory.chance(memory.blank(2), side) == Fraction(1, 2)
    # A second check of the same side repeats the first report 41 times in 50.
    assert memory.chance(first, side, 1) == Fraction(41, 50)
    assert memory.chance(first, side, -1) == Fraction(9, 50)
    # Both homes then ask their own question: the two answers agree 9 times in 10.
    assert memory.reading(first, side) == Fraction(4, 5)
    agree = sum(
        memory.chance(first, "XI", a) * memory.chance(memory.check(first, "XI", a), "IX", a) for a in (1, -1)
    )
    assert agree == Fraction(9, 10)
    # A sharp question repeats with certainty and erases a conflicting prediction.
    sharp = memory.check(memory.blank(2), "XI", 1)
    assert memory.chance(sharp, "XI", 1) == 1
    assert memory.reading(memory.check(sharp, "ZI", 1), "XI") == 0
    # A weak check keeps three fifths of a conflicting prediction.
    assert memory.reading(memory.check(sharp, "ZZ", 1), "XI") == Fraction(3, 5)
    assert memory.reading(memory.check(sharp, "ZZ", -1), "XI") == Fraction(3, 5)


def test_signed_check_is_the_measurement_rule():
    """The counts follow (k + wA) rho (k + wA) on two homes, for every check and order."""
    pauli = dict(
        I=np.eye(2), X=np.array([[0, 1], [1, 0]]), Y=np.array([[0, -1j], [1j, 0]]), Z=np.diag([1.0, -1.0])
    )

    def matrix(word):
        return np.kron(pauli[word[0]], pauli[word[1]])

    words = [a + b for a in "IXYZ" for b in "IXYZ"]
    rng = np.random.default_rng(5)
    counts, rho = memory.blank(2), np.eye(4, dtype=complex)
    checks = [w for w in words if w != "II"]
    for _ in range(40):
        a = checks[rng.integers(len(checks))]
        w = int(rng.choice((-1, 1)))
        k = sum(x != "I" for x in a)
        p = memory.chance(counts, a, w)
        if p == 0:
            w = -w
        op = k * np.eye(4) + w * matrix(a)
        born = np.trace(op @ rho @ op).real
        other = k * np.eye(4) - w * matrix(a)
        assert np.isclose(float(memory.chance(counts, a, w)), born / (born + np.trace(other @ rho @ other).real))
        counts, rho = memory.check(counts, a, w), op @ rho @ op
        for q in words:
            assert np.isclose(float(memory.reading(counts, q)), (np.trace(matrix(q) @ rho) / np.trace(rho)).real)


def test_all_vote_patterns_of_twenty_homes_settle():
    """Every one of the 2,048 vote patterns is repaired, with at most eleven reversals."""
    screen = Screen(0)
    settled, _, _ = law.settle_one_by_one(screen, law.opening(screen, 321))
    parent, order = law.tree(screen)
    children = np.concatenate(order[1:])
    h, k = screen.slot(children, parent[children])
    seen = set()
    for mask in range(2**11):
        signs = settled.copy()
        pick = [i for i in range(11) if mask >> i & 1]
        signs[h[pick], k[pick]] *= -1
        signs[screen.across[h[pick], k[pick]], screen.back[h[pick], k[pick]]] *= -1
        seen.add(tuple(law.votes(screen, signs)))
        again, (rh, rk), _ = law.settle_one_by_one(screen, signs)
        assert np.array_equal(again, settled) and len(rh) == len(pick) <= 11
    assert len(seen) == 2048


def test_a_run_is_exact_and_verifies(tmp_path):
    from .verify import verify

    summary = run(2, 321, "hinge", tmp_path, rounds=48, n_observers=64)
    assert summary["floating_point_used"] is False and summary["corners_off_target_after"] == 0
    folder = tmp_path / "level-02" / "hinge-321"
    words = read_words(folder)
    assert words[0].shape == (64, 3) and all(isinstance(x, int) for x in words[48].ravel())
    assert max(abs(x) for x in words[48].ravel()) > 2**63
    assert verify(folder)["identical"]
    # One changed stored integer is caught.
    data = bytearray((folder / "words.bin").read_bytes())
    data[-1] ^= 1
    (folder / "words.bin").write_bytes(bytes(data))
    with pytest.raises(AssertionError):
        verify(folder)
