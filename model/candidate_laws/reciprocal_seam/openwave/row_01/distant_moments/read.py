"""Recover moments of three unsorted opening currents at a single terminal listener."""

from fractions import Fraction as F
from itertools import product
from math import comb, prod
from pathlib import Path
import json
import sys

import numpy as np
import sympy as sp
from scipy.linalg import qr

from ....electric import repair_terms
from ...row_04.equal_visit import acquire
from ..closed_hosts.measure import MANIFEST, NPZ, RELEASE

HERE = Path(__file__).resolve().parent
PAIR = (52, 56)
SOURCES = ((1, 3), (10, 11), (25, 66))
# Deliberately asymmetric stationary detector noise, for exact checking.
BACKGROUND = (F(-1), F(2), F(2))


def geometry(mounted=False):
    t, c, areas, _, openings, sha = acquire.chart(1, mounted)
    assert (
        sha == NPZ and acquire.PINS[0] == MANIFEST and acquire.native.RELEASE == RELEASE
    )
    assert openings == dict.fromkeys(SOURCES, 1)
    C = c.toarray().astype(int).astype(object)
    A = np.array([F(round(6 * x), 6) for x in areas], object)
    assert all(float(x) == a for x, a in zip(A, areas))
    js = [t.seams.index(p) for p in SOURCES]
    receiver = t.seams.index(PAIR)
    # Symmetric impulse kernel, applied at the local readout.
    e = np.full(len(t.seams), F(0), object)
    e[receiver] = F(1)
    field = np.full(len(A), F(0), object)
    curve = []
    for _ in range(65):
        curve.append(tuple(e[js]))
        field -= C.T @ e / 3
        e += C @ (field / A) / 3
    assert curve[:3] == [(0, 0, 0)] * 3
    assert curve[3] == (0, F(1, 2673), F(209, 247860))
    # Independent forward displacement on three contacts, eliminating the face variable.
    x = np.full((len(e), 3), F(0), object)
    x[js, range(3)] = F(1)
    prev = x.copy()
    for r in curve:
        assert tuple(x[receiver]) == r
        prev, x = x, 2 * x - prev - C @ ((C.T @ x) / A[:, None]) / 9
    with np.load(acquire.native.RUNS / "level1-seed2026120113.npz") as data:
        shot = [
            int(data["electric"][i, list(data["neighbors"][i]).index(j)])
            for i, j in SOURCES
        ]
        assert shot == [0, 0, 0]
    return curve, shot


def powers(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]


def monomial(z, k):
    return prod(x**p for x, p in zip(z, k))


def factor(k):
    a, b, c = k
    return comb(a + b + c, a) * comb(b + c, b)


def row(r, n):
    return [monomial(r, k) for k in powers(n)]


def average(items):
    values = list(items)
    return sum(values, F(0)) / len(values)


def moments(bank):
    return [average(x**k for x in bank) for k in range(5)]


def subtract(loaded, blank):
    result = [F(1)]
    for k in range(1, 5):
        result.append(
            loaded[k] - sum(comb(k, i) * result[i] * blank[k - i] for i in range(k))
        )
    return result


def signal(g, bank, bg=BACKGROUND):
    return moments(
        [sum(a * b for a, b in zip(g, x)) + b0 for x, b0 in product(bank, bg)]
    )


def moddet(matrix, p=101):
    rows = [
        [x.numerator * pow(int(x.denominator), -1, p) % p for x in r] for r in matrix
    ]
    return int(sp.Matrix(rows).det(method="domain-ge") % p)


def analyze(curve, n):
    ncol = len(powers(n))
    exact = [row(r, n) for r in curve[3 : 3 + ncol]]
    det = moddet(exact)
    assert det == [33, 41, 40, 4][n - 1]
    a = np.array([row(r, n) for r in curve[3:]], float)
    pivots = qr(a.T, pivoting=True)[2][:ncol]
    ages = sorted(int(i) + 3 for i in pivots)
    later = [row(curve[i], n) for i in ages]
    assert any(moddet(later, p) for p in [101, 1009, 10007])

    def error(matrix):
        m = sp.Matrix(matrix)
        inv = m.inv(method="DM")
        pure = [i for i, k in enumerate(powers(n)) if n in k]
        gain = max(sum(map(abs, inv[i, :])) for i in pure)
        return dict(
            max_pure_error_multiplier=int(sp.ceiling(gain)),
            condition_inf_ceiling=int(sp.ceiling(m.norm(sp.oo) * inv.norm(sp.oo))),
        )

    return dict(
        degree=n,
        columns=ncol,
        det_mod_101=det,
        early=error(exact),
        alternate_ages=ages,
        alternate=error(later),
    )


def native_bank():
    terms = list(repair_terms(6, 0))
    assert len(terms) == 4
    assert all(abs(F(t.amplitude)) == F(1, 2) for t in terms)
    return [tuple(F(t.flux) for t in word) for word in product(terms, repeat=3)]


def tensor(bank):
    return {
        k: average(monomial(x, k) for x in bank) for n in range(1, 5) for k in powers(n)
    }


def recover(curve, local):
    # Only the receiver's five raw moments per count and its geometry enter.
    data = [subtract(r, local[0]) for r in local[1:]]
    m = {}
    for n in range(1, 5):
        keys = powers(n)
        mat = [row(r, n) for r in curve[3:18]]
        b = [reading[n] for reading in data]
        d = len(keys)
        system = sp.Matrix([a + [y] for a, y in zip(mat[:d], b[:d])])
        reduced, pivots = system.rref()
        assert pivots == tuple(range(d))
        v = [F(x) for x in reduced[:, -1]]
        assert all(sum(a * x for a, x in zip(r, v)) == y for r, y in zip(mat, b))
        m.update({k: x / factor(k) for k, x in zip(keys, v)})
    return m


def endpoints(m):
    findings = []
    for i in range(3):
        a, b, c, d = [
            m[tuple(n if j == i else 0 for j in range(3))] for n in range(1, 5)
        ]
        assert b > 0
        findings.append(
            dict(
                moments=list(map(str, [a, b, c, d])),
                twice_mean=str(2 * a),
                residual=str(d - 4 * a * c + 4 * a * a * b),
            )
        )
    return findings


def run(mounted=False):
    curve, shot = geometry(mounted)
    ranks = [analyze(curve, n) for n in range(1, 5)]
    native = native_bank()
    controls = {
        "registered": native,
        "quarters": list(product((F(3, 4), F(9, 4)), repeat=3)),
        "halves": [(F(3, 2),) * 3],
        # Two signed overshoots and six halves. All three sources are tied.
        "mixed": [(v,) * 3 for v in (F(-3, 2), F(9, 2)) + 6 * (F(3, 2),)],
        "tied": [(F(0),) * 3, (F(3),) * 3],
    }
    results = {}
    for name, bank in controls.items():
        local = [signal(r, bank) for r in curve[2:18]]
        m = recover(curve, local)
        assert m == tensor(bank)
        a, b, *_ = subtract(local[1], local[0])[1:]
        results[name] = dict(
            sources=endpoints(m),
            mixed12=str(m[1, 1, 0]),
            first_ratio=str(
                (b - a * a)
                * (sum(curve[3])) ** 2
                / (a * a * sum(x * x for x in curve[3]))
            ),
        )
        if name == "registered":
            recorded = [list(map(str, v)) for v in local]
    assert [v["first_ratio"] for v in results.values()][:3] == ["1", "1/4", "0"]
    for k in ("registered", "tied"):
        assert all(r["residual"] == "0" for r in results[k]["sources"])
    assert (
        results["mixed"]["sources"][0]["moments"][:3]
        == results["registered"]["sources"][0]["moments"][:3]
    )
    assert results["mixed"]["sources"][0]["residual"] != "0"
    return dict(
        release=RELEASE,
        manifest_sha256=MANIFEST,
        archive_sha256=NPZ,
        archived_shot=shot,
        sources=SOURCES,
        receiver=PAIR,
        first_impulse=list(map(str, curve[3])),
        conditioning=ranks,
        background=list(map(str, BACKGROUND)),
        counts_2_to_17=recorded,
        checks=results,
    )


if __name__ == "__main__":
    print(json.dumps(run("--archive" in sys.argv), indent=2))
