"""Every rank order on the ten-seat rim in the colour representation of the source."""

from itertools import combinations, permutations

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ...dynamics import RATE, PHASE_DENOMINATOR
from ..free_records.box import cli
from ..tie_code.path import path, source
from ..tie_code.study import Q, patterns, signed

# Positions use 1 for a colour slot, 4 and 5 are distinct, and 0 is a vacancy.
MIRROR = np.array([0, 1, 2, 3, 5, 4])
STOPS = (0, 1, 2, 4, 8, 16, 32)
SIGNS = {"whole": 1, "quiet": 0, "graded": -1}


def colours():
    """Generate the cyclic subspace under adjacent swaps. Verify closure in 90 words."""
    words = sorted(set(permutations([1, 1, 2, 2, 3, 3])))
    ix = {w: i for i, w in enumerate(words)}
    base = next(iter(patterns(False)))
    tensor = np.zeros(len(words))
    for w, a in signed(False).items():
        if tuple(min(t, 1) if t < 4 else t for t in w) == base:
            tensor[ix[tuple(t for t in w if t < 4)]] = a
    swaps = np.array(
        [[ix[w[:j] + (w[j + 1], w[j]) + w[j + 2 :]] for w in words] for j in range(5)]
    )
    basis = [tensor / np.linalg.norm(tensor)]
    for u in basis:
        for perm in swaps:
            v = u[perm]
            for b in basis:
                v = v - b * (v @ b)
            if np.linalg.norm(v) > 1e-9:
                basis.append(v / np.linalg.norm(v))
    b = np.stack(basis, axis=1)
    assert b.shape == (90, 5)
    ops = b.T @ b[swaps]
    ops[abs(ops) < 1e-12] = 0
    np.testing.assert_allclose(b @ ops, b[swaps], rtol=0, atol=5e-12)
    np.testing.assert_allclose(b.T @ b, np.eye(5), rtol=0, atol=5e-12)
    return words, b, ops


def support():
    out = []
    for empty in range(10):
        for weak in combinations([i for i in range(10) if i != empty], 3):
            for upper in weak:
                w = [1] * 10
                w[empty] = 0
                for j in weak:
                    w[j] = 4 if j == upper else 5
                out.append(tuple(w))
    return out


def kinetic(words, ops, sign):
    """Each right contact acts on the two physical stocks including their link."""
    index = {w: i for i, w in enumerate(words)}
    rows, cols, vals = [], [], []
    pairs = [list(zip(*np.nonzero(a), strict=True)) for a in ops]
    diag = np.zeros(len(words))
    for i, w in enumerate(words):
        for k in range(9):
            a, b = w[k : k + 2]
            phase = sign if a * b else 1
            if phase == 0:
                continue
            diag[i] += 1
            if a == b == 1:
                c = w[:k].count(1)
                for j, col in pairs[c]:
                    rows.append(5 * i + j)
                    cols.append(5 * i + col)
                    vals.append(-phase * ops[c, j, col])
            else:
                j = index[w[:k] + (b, a) + w[k + 2 :]]
                for z in range(5):
                    rows.append(i * 5 + z)
                    cols.append(j * 5 + z)
                    vals.append(-phase)
    k = RATE * (
        coo_matrix((vals, (rows, cols)), shape=(5 * len(words),) * 2).tocsr()
        + diags(np.repeat(diag, 5))
    )
    np.testing.assert_allclose((k - k.T).data, 0, rtol=0, atol=5e-12)
    return k


def setup():
    words = support()
    a = np.array(words)
    q = np.asarray(Q)[a]
    dual = np.asarray(Q)[MIRROR[a]]
    f = np.cumsum(q, axis=1)
    g = np.cumsum(dual, axis=1)
    assert np.all(f[:, -1] == 0) and np.all(g[:, -1] == 3)
    launch = np.zeros((len(words), 5))
    groups = np.zeros((10, 3, len(words)))
    weights = patterns(False)
    for i, w in enumerate(words):
        gap = w.index(0)
        labels = w[:gap] + w[gap + 1 :]
        if labels in weights:
            amp = weights[labels]
            if gap == 0:
                launch[i, 0] = amp / np.sqrt(162)
            groups[gap, labels.index(4) // 3, i] = np.sign(amp) / np.sqrt(27)
    middle = np.where(np.flatnonzero(a == 0) % 10 > 4, 4, 5)
    core = abs(np.arange(10)[None, :] - middle[:, None]) <= 1
    return words, f, g, launch.ravel(), groups.reshape(30, -1), core


def trial(k, field, launch, groups, core, q):
    h = k + diags(np.repeat(field, 5))
    e = float(launch @ (h @ launch))
    records = []
    v = launch.astype(complex)
    last = 0
    for t in STOPS:
        if t > last:
            v = expm_multiply((-1j * (t - last)) * h, v)
        last = t
        np.testing.assert_allclose(np.vdot(v, v), 1, atol=2e-11, rtol=0)
        np.testing.assert_allclose(np.vdot(v, h @ v), e, atol=2e-11, rtol=0)
        psi = v.reshape(-1, 5)
        p = (abs(psi) ** 2).sum(axis=1)
        a = groups @ psi[:, 0]
        records.append(
            dict(
                count=t,
                three_signs=float(np.vdot(a, a).real),
                original_colour=float(np.vdot(psi[:, 0], psi[:, 0]).real),
                core_e=float(p @ np.sum(core * q, axis=1) / 3),
                active_field=float(p @ field),
                vacancy_right=float(p.reshape(10, -1)[-1].sum()),
            )
        )
    return dict(active_mean=e, records=records)


def read(mounted=False):
    sites, leg = path(mounted)
    chart, _ = source()
    assert sites[-10:] == chart["rim"] and chart["leg"] == leg
    words, f, g, launch, groups, core = setup()
    _, _, ops = colours()
    out = {}
    for name, sign in SIGNS.items():
        k = kinetic(words, ops, sign)
        cases = {}
        for label, F, G in (("N", f, g), ("P", g, f)):
            q = np.diff(F, axis=1, prepend=0)
            prices = (
                ("electric", "mean", "residue") if sign == 0 else ("electric", "mean")
            )
            for price in prices:
                l2 = F * F if price == "electric" else (F * F + G * G) / 2
                if price == "residue":
                    z = 3 * (F + G) % 5
                    l2 = np.minimum(z, 5 - z) ** 2
                field = l2[:, :-1].sum(axis=1) / PHASE_DENOMINATOR
                comp = float(l2[0, -1] / PHASE_DENOMINATOR)
                assert np.all(l2[:, -1] == l2[0, -1])
                row = trial(k, field, launch, groups, core, q)
                cases[price + "_" + label] = dict(
                    companion=comp, full_mean=row["active_mean"] + comp, **row
                )
        out[name] = cases
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        rim=sites[-10:],
        companion=leg,
        columns=len(launch),
        all_words=90 * len(words),
        cases=out,
    )


if __name__ == "__main__":
    cli(read, __file__)
