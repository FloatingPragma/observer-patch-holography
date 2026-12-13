"""Bound the positive-angle generator using locally determined exact moments."""

from fractions import Fraction as F
from math import comb
import sympy as s


def polynomial(degree=10):
    # F(K)=sum a_n X^n, X=K/36. Expand X=(1+cos t)/8 into cos jt.
    a = F(1)
    coeff = [F(0)] * (degree + 1)
    err = F(1, 3 * 4**30)
    for n in range(31):
        for j in range(n + 1):
            term = a * (1 + int(j > 0)) * comb(2 * n, n - j) / 16**n
            if j > degree:
                err += term
            else:
                coeff[j] += term
        a *= F(2 * n + 2, 2 * n + 3)
    z = s.Symbol("z")
    poly = s.Poly(sum(c * s.chebyshevt(j, 8 * z - 1) for j, c in enumerate(coeff)), z)
    assert err < F(1, 10**12)
    return list(reversed(poly.all_coeffs())), err


class Atlas:
    def __init__(self, blocks):
        faces = [g for block in blocks for g in block["faces"]]
        missing = {tuple(e) for block in blocks for e in block["missing"]}
        self.sizes = [len(g) for g in faces]
        sides = {}
        self.rows = {}
        for i, group in enumerate(faces):
            for face in group:
                assert len(face) == len(set(face)) == 6
                for a, b in zip(face, face[1:] + face[:1], strict=True):
                    assert (a, b) not in sides
                    sides[a, b] = i
                    edge = tuple(sorted((a, b)))
                    if edge not in missing:
                        self.rows.setdefault(edge, []).append((i, 1 if a < b else -1))
        assert all(sides[a, b] == sides[b, a] for a, b in missing)
        self.columns = [{} for _ in faces]
        for e, pairs in self.rows.items():
            for i, x in pairs:
                self.columns[i][e] = self.columns[i].get(e, 0) + x

    def step(self, v):
        # Every required side must have both incident darts on the record.
        curl = {}
        for e, x in v.items():
            assert len(self.rows[e]) == 2
            for i, sign in self.rows[e]:
                curl[i] = curl.get(i, 0) + sign * x
        out = {}
        for i, x in curl.items():
            if x:
                factor = x * F(1, 36 * self.sizes[i])
                for e, sign in self.columns[i].items():
                    out[e] = out.get(e, 0) + sign * factor
        return {e: x for e, x in out.items() if x}

    def gram(self, links, vectors):
        coeff, err = polynomial()
        raw = []
        for v in vectors:
            raw.append({e: F(x) for e, x in zip(links, v, strict=True) if x})
        powers = [raw]
        for _ in range(5):
            powers.append([self.step(v) for v in powers[-1]])
        n = len(vectors)
        grams = []
        for k in range(11):

            def value(i, j):
                a = powers[k // 2][i]
                b = powers[k - k // 2][j]
                return sum(x * b.get(e, 0) for e, x in a.items())

            gram = s.Matrix(n, n, value)
            assert gram == gram.T
            grams.append(gram)
        approx = sum((a * g for a, g in zip(coeff, grams, strict=True)), s.zeros(n))
        return grams[0], approx, err
