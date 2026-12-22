"""Independent rational recomputation from site words, with no producer imports."""
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent


def site_form(n, marks):
    """Integer Gram matrices of raw dimer indicators and the odd-layer projection."""
    words = sorted(sum(1 << i for i in sites) for sites in combinations(range(n), marks))
    index = {w: j for j, w in enumerate(words)}
    occupations = [tuple(((w >> j) & 3).bit_count() for j in range(0, n, 2)) for w in words]
    keys = sorted(set(occupations))
    raw = np.equal.outer(np.arange(len(keys)), [keys.index(v) for v in occupations]).T.astype("int64")
    advanced = raw.copy()
    for a in range(1, n, 2):
        b = (a + 1) % n
        mask = (1 << a) | (1 << b)
        swap = [index[w ^ mask] if (w & mask).bit_count() == 1 else index[w] for w in words]
        advanced += advanced[swap]
    return keys, raw.T @ raw, raw.T @ advanced


def restrict(keys, gram, moment, winding):
    dimers = len(keys[0])
    columns = []
    seen = set()
    for word in keys:
        if word in seen:
            continue
        orbit = []
        while word not in seen:
            orbit.append(keys.index(word))
            seen.add(word)
            word = word[1:] + word[:1]
        if winding * len(orbit) % dimers:
            continue
        if winding == 0:
            components = [[1] * len(orbit)]
        elif 2 * winding == dimers:
            components = [[(-1)**j for j in range(len(orbit))]]
        else:
            assert dimers == 6
            components = [[arr[(j * winding) % 6] for j in range(len(orbit))]
                          for arr in ([2, 1, -1, -2, -1, 1], [0, 1, 1, 0, -1, -1])]
        for entries in components:
            column = np.zeros(len(keys), dtype="int64")
            column[orbit] = entries
            columns.append(column)
    modes = np.column_stack(columns)
    g = modes.T @ gram @ modes
    h = modes.T @ moment @ modes
    assert np.array_equal(g, np.diag(np.diag(g))) and np.array_equal(h, h.T)
    return sp.Matrix([[sp.Rational(int(a), (2**dimers) * int(g[i, i])) for a in row]
                      for i, row in enumerate(h)])


def count_above_fragments(form, k):
    """Exact Hermitian inertia at the physical fragment ceiling in Q(sqrt(3))."""
    keys, gram, moment = form
    m = len(keys[0])
    # Integer and sqrt(3) parts of twice cosine on the twelve angular slots.
    cos_a = (2, 0, 1, 0, -1, 0, -2, 0, -1, 0, 1, 0)
    cos_b = (0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1)
    step = 12 // m
    real_mode = k == 0 or 2*k == m
    columns = [[], []]
    used = set()
    for word in keys:
        if word in used:
            continue
        orbit = []
        while word not in used:
            used.add(word)
            orbit.append(keys.index(word))
            word = word[1:] + word[:1]
        if k * len(orbit) % m:
            continue
        for phase in ((0,) if real_mode else (0, -3)):
            for part, values in zip(columns, (cos_a, cos_b), strict=True):
                column = np.zeros(len(keys), dtype="int64")
                column[orbit] = [values[(j*k*step + phase) % 12] for j in range(len(orbit))]
                part.append(column)
    a, b = (np.column_stack(part) for part in columns)

    def exact_form(h):
        return (sp.Matrix(a.T@h@a + 3*b.T@h@b)
                + sp.sqrt(3)*sp.Matrix(a.T@h@b + b.T@h@a))

    def single(j):
        angle = (j*step) % 12
        return (2 + cos_a[angle] + sp.sqrt(3)*cos_b[angle]) / sp.Integer(4)

    ceiling = max((single(j)*single(k-j)).expand() for j in range(m))
    diff = (exact_form(moment) - 2**m * ceiling * exact_form(gram)).applyfunc(sp.expand)
    domain_matrix = diff.to_DM(extension=True)
    coefficients = [domain_matrix.domain.to_sympy(v) for v in domain_matrix.charpoly()]
    signs = [sp.sign(v) for v in coefficients if v != 0]
    assert set(signs) <= {-1, 1}
    # Descartes is exact here because the shifted form is symmetric and all
    # its roots are real. Conjugate windings double the real multiplicity.
    positive = sum(a != b for a, b in zip(signs, signs[1:]))
    multiplicity = 1 if real_mode else 2
    assert positive % multiplicity == 0
    return float(ceiling), positive // multiplicity


def exact_spectra():
    receipt = json.loads((HERE / "results.json").read_text())
    x = sp.Symbol("x")
    for n, block in ((12, "cell"), (24, "federation")):
        form = site_form(n, 2)
        transfer = restrict(*form, n // 4)
        polynomial = (16 * transfer).charpoly(x).as_expr()
        expected = x * (x - 5)**2 if n == 12 else x * (x**3 - 10*x**2 + 29*x - 22)**2
        assert sp.expand(polynomial - expected) == 0
        assert len(receipt[block]["port_cycle"]) == n
        windings = receipt[block]["all_total_windings"]
        for k in range(n // 4 + 1):
            ceiling, count = count_above_fragments(form, k)
            assert count == (0 if k < 2 else 2 if k == n//4 else 1)
            for j in {k, (-k) % (n//2)}:
                row = windings[j]
                assert abs(row["fragment_ceiling"] - ceiling) < 1e-11
                assert sum(v > ceiling + 1e-10 for v in row["amplitudes"]) == count
    top_factors = {}
    for count in range(1, 5):
        form = site_form(12, count)
        published = receipt["inventory_on_cell"][str(count)]["largest_amplitudes_by_winding"]
        for k in range(4):
            matrix = restrict(*form, k)
            polynomial = sp.Poly(matrix.charpoly(x).as_expr(), x)
            intervals = polynomial.intervals(eps=sp.Rational(1, 10**13))
            (lo, hi), _ = intervals[-1]
            for j in {k, (-k) % 6}:
                assert float(lo) - 1e-11 <= published[j] <= float(hi) + 1e-11
            if k == 3:
                top_factors[count] = next(f.as_expr() for f, _ in polynomial.factor_list()[1]
                                          if f.count_roots(lo, hi) or (lo == hi and f.eval(lo) == 0))
    assert sp.expand(top_factors[3] - top_factors[4]) == 0
    return top_factors


if __name__ == "__main__":
    print("Exact site-word spectra verified. Top cell factors at alternating winding:", exact_spectra())
