"""Signed travel through the two paths, independently propagated on all colour words."""

from itertools import accumulate

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ....electric import CHARGE_THIRDS as Q, swap_term
from ...row_13.tagged_composites import singlet
from .lines import WORDS, patterns


def open_pick(k):
    return list(range(k, 9)) + list(range(7, k - 1, -1))


def run(word, b, steps):
    s = list(word)
    f = [b + r for r in accumulate(Q[x] for x in s)]
    assert f[-1] == b
    for i in steps:
        j = (i + 1) % 10
        w = swap_term(s[i], s[j], f[i])
        s[i], s[j], f[i] = w.left, w.right, w.flux
        assert w.amplitude == 1
    assert all(f[i] - f[i - 1] == Q[s[i]] for i in range(10))
    return tuple(s), f


def chamber(target, b):
    """Full internal Hamiltonian and both exterior electric prices, no reduction."""
    words = []
    for s in target.sites:
        for c in WORDS:
            labels = iter(c)
            words.append(
                tuple(next(labels) if t == 1 else t for t in s) + (4 + target.p,)
            )
    ws = np.array(words)
    assert len(ws) == 22680
    index = {w: i for i, w in enumerate(words)}
    n = len(ws)
    r = np.arange(n)
    f = b + np.cumsum(np.array(Q)[ws], axis=1)
    assert np.all(f[:, -1] == b)
    diag = 8 * 9 + (f**2).sum(axis=1)
    dest = [r]
    for j in range(8):
        perm = np.arange(10)
        perm[j], perm[j + 1] = j + 1, j
        shifted = ws[:, perm]
        other = np.array([index[tuple(w)] for w in shifted])
        assert np.array_equal(other[other], r)
        assert np.all(
            f[other, j] == f[:, j] - np.array(Q)[ws[:, j]] + np.array(Q)[ws[:, j + 1]]
        )
        dest.append(other)
    h = coo_matrix(
        (np.r_[diag, np.full(8 * n, -9)], (np.tile(r, 9), np.concatenate(dest))),
        shape=(n, n),
    )
    return words, index, h.tocsr() / 18


def banks(x, y, keep=True):
    if not keep:
        return [(abs(x) ** 2 + abs(y) ** 2) / 4] * 4
    return [abs(x + z * y) ** 2 / 4 for z in (1, -1, 1j, -1j)]


def value(row, tol=1e-8):
    x, y, z, t = row
    assert x + y > 1e-10 and abs(x + y - z - t) < 1e-11
    p = complex(x - y, z - t) / (x + y)
    assert abs(abs(p) - 1) < tol
    return p


def read(history, tol=1e-8):
    phases = [value(r, tol) for r in history]
    assert abs(phases[0] - 1) < 1e-9
    assert abs(phases[1] ** 2 - phases[2]) < tol
    # Independent isolated neutral stock and vacancy exchange hand.
    t = 2 * np.arcsin(np.sqrt(round(float(np.sin(0.5) ** 2), 12)))
    return float(np.angle(phases[1]) / t)


def compare_pulse(ni, po, tag_n, tag_p):
    data = []
    for target, u, e, b in (ni, po):
        words, index, h = chamber(target, b)
        v = u.ravel()
        assert np.linalg.norm(h @ v - e * v) < 1e-11
        evolved = expm_multiply(-1j * h, v, start=0, stop=2, num=3)
        data.append((words, index, evolved))
    words, _, a = data[0]
    _, index, b = data[1]
    steps = open_pick(0) + [9] + open_pick(5)
    pick, out = [], []
    for i, word in enumerate(words):
        # Check every placement. Colour values can be passed through this
        # permutation by rank, since all their charge writes are identical.
        if i % len(WORDS) == 0:
            delivered, f = run(word, 0, steps)
            assert f[9] == -Q[word[0]]
            assert delivered[9] == word[5] and delivered[5] == 4
            restored, old = run(delivered, f[-1], steps[::-1])
            assert restored == word and old[-1] == 0
            assert run(word, 0, open_pick(5))[1][-1] == 0
            # Across the other end the lower crossing writes -3.
            if word[5] == 5:
                crossing = list(range(4, -1, -1)) + [9] + list(range(5))
                assert run(word, 0, crossing)[1][-1] == -3
        if word[0] <= 3 and word[5] == 5:
            pick.append(i)
            out.append(index[word[:5] + (4,) + word[6:9] + (5,)])
    assert len(set(out)) == len(pick)
    # Propagating the analysed bra is identical to propagating the
    # early arm. Sectors omitted here are rejected by the terminal filter.
    early = b[:, out] @ a[0, pick]
    late = a[:, pick] @ b[0, out]
    result = dict(programme=steps, reachable=len(pick), selected=abs(early[0]) ** 2)
    for name, x, y, rate in [
        ("forward", early, late, tag_p),
        ("inverse", late, early, tag_n),
    ]:
        history = [banks(s, t) for s, t in zip(x, y)]
        tagged = [[p * rate for p in row] for row in history]
        q = read(history)
        assert abs(q - read(tagged)) < 1e-10
        result[name] = dict(phase_counters=history, accepted_with_tag=tagged, release=q)
    assert abs(result["forward"]["release"] - ni[2] + po[2]) < 1e-10
    assert abs(result["forward"]["release"] + result["inverse"]["release"]) < 1e-11
    result["dephased"] = banks(early[1], late[1], False)
    return result


def calibration():
    """Exchange- and electric-price matched blank, independent of the low lines."""
    compatible = []
    for w in patterns(9, 0):
        if w[0] != 1:
            continue
        for k in range(1, 9):
            if w[k] != 5:
                continue
            s = w + (4,)
            _, x = run(s, 0, [])
            t, y = run(s, 0, open_pick(0) + [9] + open_pick(k))
            same = all((s[j] == s[j + 1]) == (t[j] == t[j + 1]) for j in range(8))
            if sum(i**2 for i in x[:8]) == sum(i**2 for i in y[:8]) and same:
                assert x[8:] == [0, 0] and y[8:] == [2, -1]
                compatible.append([list(w), k, x, y])
    s = (1, 1, 5, 1, 1, 5, 4, 1, 1, 4)
    word, k, x, y = next(a for a in compatible if a[0] == list(s[:9]) and a[1] == 2)
    assert sum(i**2 for i in x[:8]) == sum(i**2 for i in y[:8]) == 16
    # All three pair projections on this prepared colour singlet pass.
    weights = singlet(((0, 1), (2, 3), (4, 5)))
    for w, amp in weights.items():
        for j in (0, 2, 4):
            assert weights[w[:j] + (w[j + 1], w[j]) + w[j + 2 :]] == -amp
    # Move the station onto the enrolled exterior branch, leaving a vacancy.
    # Each added edge then has price 9/18 in P, zero in N.
    leg = []
    for code in [4, 5]:
        transfer = swap_term(code, 0, 0)
        undo = swap_term(transfer.left, transfer.right, transfer.flux)
        assert (undo.left, undo.right, undo.flux) == (code, 0, 0)
        assert transfer.flux == -Q[code]
        leg.append(int(transfer.flux**2))
    return dict(matched=compatible, calibration=[word, k], branch_price_x18=leg)
