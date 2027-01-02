"""Small alternating families for FRAGMENTS.md. Run with assertions enabled."""

from cmath import exp
from itertools import combinations, product
from math import pi, prod, sqrt
from pathlib import Path
from runpy import run_path

U = run_path(str(Path(__file__).with_name("unequal.py")))
dot, norm2 = U["dot"], U["norm2"]


def wave(b, n):
    return exp(2j * pi * b / n) / sqrt(n)


def groups(q, later, s, nu):
    """Lemma 3, in a fixed group order for these tests."""
    basis = [[float(i == j) for j in range(q)] for i in range(q)]
    chain = []
    regular = {(u, ()): u for u in range(s)}
    for n in later:
        end = q // n * n
        new = [
            [sum(wave(a * b, n) * basis[i + a][r] for a in range(n)) for r in range(q)]
            for i in range(0, end, n)
            for b in range(n)
        ]
        rest = basis[end:]
        chain.append([new[b::n] + (rest if not b else []) for b in range(n)])
        regular = {
            (u, (*path, b)): i // n * n + b
            for (u, path), i in regular.items()
            if i < end
            for b in range(n)
        }
        basis = new + rest
    assert len(regular) >= nu * s * prod(later)
    final = [
        [sum(wave(i * k, q) * basis[i][r] for i in range(q)) for r in range(q)]
        for k in range(q)
    ]
    return chain, regular, final


def split(v, rows):
    """Rows (label,vector) for nonzero labels. Label 0 takes the complement."""
    parts = {}
    zero = list(v)
    for label, f in rows:
        z = dot(f, v)
        if z:
            w = parts.setdefault(label, [0j] * len(v))
            for i, c in enumerate(f):
                w[i] += z * c
                zero[i] -= z * c
    parts[0] = zero
    return parts


def orthogonal(vectors):
    return all(abs(dot(a, b)) < 1e-10 for a, b in combinations(vectors, 2))


def run(d, K, j, eps, second):
    q, s, L, h, p, mu = U["numbers"](d, K, j, eps, second)
    p = float(p)
    later = d[j + 1 :]
    nu = 0.5 if second else 1
    chain, Z, final = groups(q, later, s, nu)
    n = L * s * prod(later)
    dim = h + 2 * L * q

    def unit(i):
        v = [0j] * dim
        v[i] = 1
        return v

    def embed(f, z):
        return [0j] * h + [a * b / sqrt(L) for _ in range(L) for a in f for b in z]

    def at(row, u, r):
        return h + 2 * (q * row + u) + r

    psi = [sqrt((1 - p) / h)] * h + [
        sqrt(p / s) * wave(row, L) * (u < s) * (r == 0)
        for row, u, r in product(range(L), range(q), range(2))
    ]
    assert abs(norm2(psi) - 1) < 1e-11
    events = [[] for _ in d]
    record = []
    for row, u, r in product(range(L), range(s), range(2)):
        b = row * s + u
        if b:
            f = unit(at(row, u, r))
            events[j].append((b, f))
            g = f.copy()
            for i in range(L):
                g[at(i, u, r)] -= 1 / L
            record.append((b, g))
    if later:
        # First labels are among the most productive in this group order.
        n0 = later[0] // 2
        Z = {(u, path) for u, path in Z if path[0] < n0}
        for b, sign in product(range(n0), range(2)):
            label = 2 * b + sign
            if label:
                for f in chain[0][b]:
                    events[j + 1].append((label, embed(f, [wave(0, 2), wave(sign, 2)])))
        for i, E in enumerate(chain[1:], j + 2):
            events[i] = [(b, embed(f, (0, 1))) for b in range(1, len(E)) for f in E[b]]

    def regular(path):
        b = path[j]
        if b >= L * s:
            return False
        if not later:
            return True
        t = path[j + 1]
        return t < 2 * n0 and (b % s, (t // 2, *path[j + 2 :])) in Z

    def branches(indices):
        level = {(): psi}
        for i in indices:
            level = {
                (*a, b): w
                for a, v in level.items()
                for b, w in split(v, events[i]).items()
                if norm2(w) > 1e-22
            }
        assert abs(sum(map(norm2, level.values())) - 1) < 1e-10
        return level

    merged = branches(range(len(d)))
    zero = (0,) * len(d)
    valid = [a for a in merged if regular(a)]
    assert zero in valid and len(valid) >= max(2, 2 * nu * n / 3)
    small = sqrt(p / (2 * L * q * n)) / (2 if later else 1)
    # Use a finite phase grid for demonstrations. The theorem is by averaging.
    total = 0
    terminal = []
    for k in range(h):
        signal = embed(final[k], (0, 1) if later else (1, 0))
        overlaps = [dot(signal, merged[a]) / sqrt(2) for a in valid]
        assert max(abs(abs(z) - small) for z in overlaps) < 1e-10
        best = -1
        for i in range(32):
            phase = exp(2j * pi * i / 32)
            t = [(x + phase * y) / sqrt(2) for x, y in zip(unit(k), signal)]
            z = [dot(t, merged[a]) for a in valid]
            z0 = z[valid.index(zero)]
            selected = [c for c in z if (c * z0.conjugate()).real > 0]
            value = abs(sum(selected)) ** 2 - norm2(selected)
            if value > best:
                best, tau = value, t
        terminal.append((k + 1, tau))
        total += best
    events.append(terminal)
    for i, rows in enumerate(events):
        assert orthogonal([v for _, v in rows])
        if i > j:
            assert all(abs(dot(f, g)) < 1e-11 for _, f in rows for _, g in record)
    P, _, G = U["tails"](d, K)
    a = float(mu) * min(eps * d[j] * G[j + 1], P[j + 1])
    assert total / 3 >= 0.001 * sqrt(a) + 0.000007 * a

    # Check true labels on isolated branches, including the terminal test.
    for side in (0, 1):
        dates = list(range(side, len(events), 2))
        isolated = branches(dates)
        assert orthogonal(isolated.values())
        size = prod((*d, K)[i] for i in dates)
        errors = {}
        for path, v in isolated.items():
            assert all(i == j or i == len(d) or b == 0 for i, b in zip(dates, path))
            if j in dates:
                effect = split(v, record).get(path[dates.index(j)], [0j] * dim)
                errors[path] = max(0, norm2(v) - dot(v, effect).real)
            else:
                errors[path] = 0
        wrong = sum(errors.values())
        assert wrong <= eps + 1e-11
        assert len(isolated) <= size
        for path, v in isolated.items():
            e = errors[path]
            pad = (1 / size + e / wrong) / 2 if wrong else 1 / size
            assert pad > 0 and e / (norm2(v) + 2 * pad) <= eps + 1e-10


def unguarded():
    """Without the flag, j and j+2 can interfere inside their own family."""
    p = 1 / 16
    v = [sqrt(1 - p), sqrt(p / 2), -sqrt(p / 2)]
    branches = split(v, [(1, [0, 0, 1])])
    eta = [0, 1 / sqrt(2), 1 / sqrt(2)]
    a, b = (split(branches[i], [(1, eta)])[1] for i in (0, 1))
    assert abs(dot(a, b) + p / 4) < 1e-12


def copies():
    """Three possible labels, three disjoint slots. Inverse shifts on all inputs."""
    states = list(product(range(3), repeat=3))
    for b in range(3):

        def shift(x):
            return tuple((a + b) % 3 for a in x)

        assert {shift(x) for x in states} == set(states)
        assert shift((0, 0, 0)) == (b,) * 3
        for x in states:
            for i, a in product(range(3), repeat=2):
                assert (shift(x)[i] == a) == (x[i] == (a - b) % 3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    copies()
    unguarded()
    cases = 0
    for d, K, j in [
        ((2,), 2, 0),
        ((3, 2), 2, 0),
        ((4, 3, 2), 3, 0),
        ((3, 5, 2), 2, 0),
        ((2, 3, 3, 2), 3, 1),
        ((2, 3, 2, 3), 2, 0),
        ((2, 3, 3), 2, 2),
    ]:
        for eps in (1e-4, 0.5):
            for second in (False, True) if j + 1 < len(d) else (False,):
                run(d, K, j, eps, second)
                cases += 1
    print(
        cases,
        "alternating experiments. Conditional errors, family orthogonality, discrepancy and shift checks passed.",
    )
