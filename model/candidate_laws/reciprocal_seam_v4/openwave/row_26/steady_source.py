"""Finite sampling of all steady colour-invariant effects on the six live holders."""

from functools import lru_cache
from itertools import product, combinations
from hashlib import sha256
import json
from pathlib import Path

from flint import fmpz_poly
import numpy as np

from . import spectrum_bound as spec, exterior_balance as end

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**11
WORDS = np.array(list(product(range(3), repeat=6)))
A = (1, 3)
B = (0, 2, 4)


def lift(p):
    # Delay z at a ratio of sweep eigenvalues. Clear all denominators.
    x = fmpz_poly([0, 1])
    c = fmpz_poly([1, 0, 1]) * spec.D**2
    q = fmpz_poly([1])
    for j, a in enumerate(p.all_coeffs()[1:], 1):
        q = q * c + int(a) * x**j
    return q // q.content()


@lru_cache(maxsize=1)
def filters():
    words = {k: spec.word_traces(k, 64) for k in spec.SHAPES}
    cross = spec.Poly(1, spec.X, domain=spec.ZZ)
    one = spec.Poly(spec.X - 2 * spec.D**2, spec.X, domain=spec.ZZ)
    same = cross
    for k in words:
        blocks = spec.specht_traces(k, words)
        if min(blocks[:, 0, 0]) > 0:
            p = spec.difference_polynomial(*blocks)
            assert p.eval(2 * spec.D**2) != 0
            cross = cross.lcm(p.sqf_part())
        for b in blocks:
            if b[0, 0]:
                same = same.lcm(spec.difference_polynomial(b, b).sqf_part().exquo(one))
    both = same.lcm(cross)
    assert both.eval(-2 * spec.D**2) != 0 and both.eval(2 * spec.D**2) != 0
    return lift(cross), lift(both)


def weights():
    _, q = filters()
    assert min(q) > 0
    return np.array([int(c) / int(q(1)) for c in q])


def index(x):
    return x @ 3 ** np.arange(5, -1, -1)


def perm(w, i, j):
    x = w.copy()
    x[:, [i, j]] = x[:, [j, i]]
    return index(x)


def step(u, edges, sign=1):
    for j in edges:
        u = (u + sign * 1j * u[perm(WORDS, j, j + 1)]) / (1 + sign * 1j)
    return u


def modes():
    """Joint unrotated six-colour modes at A. Apply all common frame choices."""
    # Construct the sector columns after common rotation, not a product
    # reconstructed from the two interior marginals.
    w = end.ref.certificate()
    v = step(np.array(list(end.eigenvectors())).T, A, -1).reshape(
        (3,) * 6 + (len(w) - 1,)
    )
    out = []
    for u, p in end.frames():
        t = v
        for j in range(6):
            t = np.moveaxis(np.tensordot(u, t, axes=(1, j)), 0, j)
        out.append(t.reshape(729, -1) * np.sqrt(p * np.array(w[:-1])))
    return np.column_stack(out), w[-1]


@lru_cache(maxsize=1)
def reference():
    z, p = modes()
    return z @ z.conj().T + p * np.eye(729) / 729


def active(w):
    # Local effects are pulled back to the first stop before A.
    eye = np.eye(len(w))
    loc = {v: j for j, v in enumerate(index(w))}
    p = [(eye - eye[[loc[k] for k in perm(w, j, j + 1)]]) / 2 for j in range(5)]
    t = [eye - (1 + 1j) * h for h in p]
    a = t[1] @ t[3]
    f = t[0] @ t[2] @ t[4] @ a
    left = p[1] + 2 * t[1].conj().T @ p[2] @ t[1]
    r = p[3] + 2 * t[3].conj().T @ p[2] @ t[3]
    return f, np.array(
        [h if j in A else a.conj().T @ h @ a for j, h in enumerate(p)] + [left, r]
    )


def groups():
    for i in range(7):
        for j in range(7 - i):
            yield np.flatnonzero(
                ((WORDS == 0).sum(1) == i) & ((WORDS == 1).sum(1) == j)
            )


@lru_cache(maxsize=1)
def steady():
    """Apply the finite positive weights to each effect, sharing count blocks."""
    ages = weights()
    out = np.zeros((7, 729, 729), complex)
    cache = {}
    for ids in groups():
        w = WORDS[ids]
        counts = np.bincount(w.ravel(), minlength=3)
        ren = np.argsort(np.argsort(-counts, kind="stable"))
        order = np.argsort(index(ren[w]))
        ids = ids[order]
        key = tuple(sorted(counts))
        if key not in cache:
            f, r = active(ren[w][order])
            # Horner on the conjugation map.
            m = ages[-1] * r
            for a in ages[-2::-1]:
                m = f.conj().T @ m @ f + a * r
            assert np.max(abs(m - f.conj().T @ m @ f)) < 1e-12
            cache[key] = m
        out[:, ids[:, None], ids] = cache[key]
    return out


def tangent():
    # The two opposite entropy changes at A. Keep the actual 1/729.
    eye = np.eye(729)
    d = eye[perm(WORDS, 1, 3)] - eye[perm(WORDS, 1, 2)]
    return step(step(d, A, -1).conj().T, A, -1).conj().T / 729


def measure(x):
    return np.einsum("kij,ji->k", steady(), x).real


def pack(x):
    return np.rint(SCALE * np.asarray(x)).astype(np.int64).tolist()


def describe(q):
    return dict(
        degree=q.degree(),
        denominator=str(q(1)),
        sha256=sha256(",".join(map(str, q)).encode()).hexdigest(),
    )


def report():
    odd, all_ages = filters()
    rho = reference()
    base = measure(rho)
    arms = {}
    for i, j in combinations(range(6), 2):
        pair = []
        for sign in (1, -1):
            table, post = end.shared_pointer.pointer(rho, WORDS.T, (i, j), sign)
            m = measure(post)
            pair.append(
                dict(
                    pointer=pack(table),
                    repeat=pack((3 - m[:5]) / 4),
                    central=pack(m[5:]),
                    flag=pack((17 - np.mean(m[5:])) / 432),
                )
            )
        arms[f"{i}{j}"] = pair
    return dict(
        scale=SCALE,
        odd=describe(odd),
        steady=describe(all_ages),
        weights=list(map(str, all_ages)),
        reference=pack(base),
        opposed_slope=pack(measure(tangent())),
        arms=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
