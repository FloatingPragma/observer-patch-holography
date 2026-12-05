"""Group average of the code charge reader and the fixed-charge reader on one cell, in exact arithmetic.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/charge_average.py

All numbers are exact elements of Q(sqrt5, i) (class Q below). The 120 signed lifts come from lifts.py.

1. Average. (1/120) sum_g W_g P_lower W_g^dag on the weak levels, and the same with k = 2 and 3 weak stocks turned
   by the same lift. Schur's lemma gives I/2 for the irreducible weak block; the script checks it exactly. With the
   full turn z (colour block I, weak block -I, determinant 1, port map the identity) this gives the mean code charge
   (-k/2 - d + c/3) e on every invariant subspace of a one-cell filling with k weak stocks, d doubles and c colour
   stocks, and the full turn (-1)^k on every record factor turned through the port map.
2. Fixed-charge reader. The largest subspace of the code charge -e eigenspace that the generators map into itself,
   found by exact subspace iteration (no characters), with the full-turn eigenvalues on it. The vertex turns at
   ports 2 and 6 generate all 120 lifts (checked in lifts.py), so invariance under them is invariance under the
   group. Run on the code block, on code x port address under the declared recharting, booked port permutation and
   both, on two and three weak stocks, and on the four lifts that keep the lower line.
3. Controls that the reader must resolve: a changed charge assignment (both weak levels read -e) and a declared
   two-level record turned by the Galois conjugate of the weak block with the code held.
Writes charge-average.json beside this file.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
import lifts as L  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS  # noqa: E402
from model.experiments.joined_seam.replay import WEAK_UP, WEAK_DOWN, DOUBLE, VACANT  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
INPUTS = ["model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json",
          "model/candidate_laws/reciprocal_seam/coupled/make_tables.py",
          "model/experiments/joined_seam/current_epoch.py",
          "model/candidate_laws/reciprocal_seam/electric.py",
          "model/experiments/joined_seam/replay.py"]


class Q:
    """a + b sqrt5 + i (c + d sqrt5) with rational a, b, c, d."""
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = F(a), F(b), F(c), F(d)

    def __add__(self, o):
        return Q(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    def __sub__(self, o):
        return Q(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d)

    def __neg__(self):
        return Q(-self.a, -self.b, -self.c, -self.d)

    def __mul__(self, o):
        def m(p, q, r, t):
            return p * r + 5 * q * t, p * t + q * r
        xu, yv = m(self.a, self.b, o.a, o.b), m(self.c, self.d, o.c, o.d)
        xv, yu = m(self.a, self.b, o.c, o.d), m(self.c, self.d, o.a, o.b)
        return Q(xu[0] - yv[0], xu[1] - yv[1], xv[0] + yu[0], xv[1] + yu[1])

    def conj(self):
        return Q(self.a, self.b, -self.c, -self.d)

    def inv(self):
        n = self * self.conj()
        den = n.a * n.a - 5 * n.b * n.b
        return self.conj() * Q(n.a / den, -n.b / den)

    def zero(self):
        return not (self.a or self.b or self.c or self.d)

    def __eq__(self, o):
        return (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d)


ZERO, ONE = Q(0), Q(1)
_S, _J = sp.symbols("s j")


def conv(x):
    """Exact conversion of an expanded sympy element of Q(sqrt5, i)."""
    poly = sp.Poly(sp.expand(sp.sympify(x)).xreplace({L.S5: _S, sp.I: _J}), _S, _J)
    acc = [F(0)] * 4
    for (ds, dj), c in poly.terms():
        acc[2 * (dj % 2) + ds % 2] += F(int(c.p), int(c.q)) * 5 ** (ds // 2) * (-1) ** (dj // 2)
    return Q(*acc)


def mat(m):
    return [[conv(m[i, j]) for j in range(m.shape[1])] for i in range(m.shape[0])]


def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def matmul(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b)) if not a[i][k].zero()), ZERO)
             for j in range(len(b[0]))] for i in range(len(a))]


def dagger(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def kron(a, b):
    return [[x * y for x in ra for y in rb] for ra in a for rb in b]


def apply(m, v):
    return [sum((m[i][k] * v[k] for k in range(len(v)) if not v[k].zero()), ZERO) for i in range(len(m))]


def rref(rows, n):
    A = [r[:] for r in rows]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if not A[i][c].zero()), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = A[r][c].inv()
        A[r] = [x * inv for x in A[r]]
        for i in range(len(A)):
            if i != r and not A[i][c].zero():
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def nullspace(rows, n):
    """Basis of {x : row . x = 0 for every row} (bilinear pairing)."""
    if not rows:
        return [[ONE if i == j else ZERO for i in range(n)] for j in range(n)]
    R, piv = rref(rows, n)
    out = []
    for f in (c for c in range(n) if c not in piv):
        x = [ZERO] * n
        x[f] = ONE
        for row, pc in zip(R, piv):
            x[pc] = -row[f]
        out.append(x)
    return out


def rank(vectors, n):
    return len(rref(vectors, n)[1]) if vectors else 0


def largest_invariant(gens, basis, n):
    """Largest subspace of span(basis) that every generator maps into itself."""
    B = basis
    while B:
        ann = nullspace(B, n)                     # rows annihilating span(B)
        images = [[apply(g, b) for b in B] for g in gens]
        cons = [[sum((a[k] * gb[k] for k in range(n) if not a[k].zero()), ZERO) for gb in imgs]
                for imgs in images for a in ann]
        Y = nullspace(cons, len(B))
        if len(Y) == len(B):
            return B
        B = [[sum((y[j] * B[j][k] for j in range(len(B)) if not y[j].zero()), ZERO) for k in range(n)]
             for y in Y]
    return B


def reader(gens, z, n, fixed_charge_indices, lower_indices=()):
    """Fixed-charge reader: largest invariant subspace in one code charge eigenspace and the full turn on it."""
    basis = [[ONE if i == k else ZERO for i in range(n)] for k in fixed_charge_indices]
    B = largest_invariant(gens, basis, n)
    m = len(B)
    zb = [apply(z, b) for b in B]
    plus = m - rank([[x - y for x, y in zip(u, b)] for u, b in zip(zb, B)], n)
    minus = m - rank([[x + y for x, y in zip(u, b)] for u, b in zip(zb, B)], n)
    out = {"fixed_charge_dimension": len(basis), "largest_invariant_dimension": m,
           "full_turn_plus_one_dimension": plus, "full_turn_minus_one_dimension": minus}
    if lower_indices:
        out["weight_on_lower_rows_is_zero"] = all(b[i].zero() for b in B for i in lower_indices)
    return out


def perm(g):
    m = [[ZERO] * 12 for _ in range(12)]
    for p in range(12):
        m[g[p]][p] = ONE
    return m


def code3(weak, det):
    """Code block (upper, lower, double): weak block and the double phase det(weak)."""
    return [[weak[0][0], weak[0][1], ZERO], [weak[1][0], weak[1][1], ZERO], [ZERO, ZERO, det]]


def digests():
    return {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS}


def main():
    v, w, rot, lifts = L.lifts()
    W = [mat(e["weak"]) for e in lifts]
    dets = [conv(e["weak"].det()) for e in lifts]
    assert all(d == ONE for d in dets)
    identity_map = tuple(range(12))
    zlift = next(e for e in lifts if e["map"] == identity_map and e["word"])
    z_check = {"colour_block_identity": zlift["colour"] == sp.eye(3),
               "weak_block_minus_identity": mat(zlift["weak"]) == mat(-sp.eye(2)),
               "port_map_identity": zlift["map"] == identity_map,
               "weak_determinant_one_on_every_lift": True}
    assert all(z_check.values())
    assert CHARGE_THIRDS[WEAK_UP] == 0 and CHARGE_THIRDS[WEAK_DOWN] == -3 and CHARGE_THIRDS[DOUBLE] == -3
    assert {CHARGE_THIRDS[c] for c in (1, 2, 3)} == {1} and CHARGE_THIRDS[VACANT] == 0

    # 1. group average of the lower projector, k = 1, 2, 3 weak stocks turned by the same lift
    low = [[ZERO, ZERO], [ZERO, ONE]]
    average = {}
    for k in (1, 2, 3):
        for pos in range(k):
            factors = [low if i == pos else eye(2) for i in range(k)]
            P = factors[0]
            for f in factors[1:]:
                P = kron(P, f)
            total = [[ZERO] * 2 ** k for _ in range(2 ** k)]
            for Wg in W:
                U = Wg
                for _ in range(k - 1):
                    U = kron(U, Wg)
                T = matmul(matmul(U, P), dagger(U))
                total = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(total, T)]
            half = [[Q(F(len(W), 2)) if i == j else ZERO for j in range(2 ** k)] for i in range(2 ** k)]
            average[f"{k} weak stocks, lower projector on stock {pos + 1}"] = total == half
    assert all(average.values())

    # consequence for every one-cell filling: mean code charge in units of e/6, full turn (-1)^k
    fillings = [(k, d, c) for k in range(13) for d in range(13) for c in range(13) if k + d + c <= 12]
    sixths = {f: -3 * f[0] - 6 * f[1] + 2 * f[2] for f in fillings}
    odd = [f for f in fillings if f[0] % 2]
    filling_check = {"fillings_with_at_most_12_stocks": len(fillings), "fillings_with_odd_k": len(odd),
                     "odd_k_fillings_whose_mean_is_an_odd_multiple_of_e_over_6": sum(sixths[f] % 2 == 1 for f in odd),
                     "odd_k_fillings_with_mean_minus_e": sum(sixths[f] == -6 for f in odd)}
    assert filling_check["odd_k_fillings_whose_mean_is_an_odd_multiple_of_e_over_6"] == len(odd)
    assert filling_check["odd_k_fillings_with_mean_minus_e"] == 0

    # 2. fixed-charge reader on exact generators (vertex turns at ports 2 and 6)
    gen_lifts = [next(e for e in lifts if e["word"] == (p,)) for p in (2, 6)]
    genW = [mat(e["weak"]) for e in gen_lifts]
    zW = mat(zlift["weak"])
    levels = (WEAK_UP, WEAK_DOWN, DOUBLE)

    def minus_e(charges):
        return [i for i, lev in enumerate(levels) if charges[lev] == -3]

    changed = list(CHARGE_THIRDS)
    changed[WEAK_UP] = -3
    gens3 = [code3(g, ONE) for g in genW]
    z3 = code3(zW, ONE)
    res = {"code block (upper, lower, double), declared recharting":
           reader(gens3, z3, 3, minus_e(CHARGE_THIRDS), lower_indices=(1,))}
    # code x port address (36): composite, booked port permutation only, recharting only
    P = [perm(e["map"]) for e in gen_lifts]
    I3, I12 = eye(3), eye(12)
    z36 = kron(z3, I12)
    idx36 = lambda charges: [12 * i + p for i in minus_e(charges) for p in range(12)]
    lower36 = tuple(12 + p for p in range(12))
    res["code x port address, recharting and booked permutation together"] = reader(
        [kron(c, p) for c, p in zip(gens3, P)], z36, 36, idx36(CHARGE_THIRDS), lower36)
    res["code x port address, booked permutation only"] = reader(
        [kron(I3, p) for p in P], kron(I3, I12), 36, idx36(CHARGE_THIRDS), lower36)
    res["code x port address, declared recharting only"] = reader(
        [kron(c, I12) for c in gens3], z36, 36, idx36(CHARGE_THIRDS), lower36)
    # two and three weak stocks turned by the same lift, every fixed total code charge
    for k in (2, 3):
        gk, zk = genW, zW
        for _ in range(k - 1):
            gk = [kron(a, b) for a, b in zip(gk, genW)]
            zk = kron(zk, zW)
        for nlow in range(k + 1):
            sel = [i for i, bits in enumerate(product((0, 1), repeat=k)) if sum(bits) == nlow]
            res[f"{k} weak stocks, total code charge {-nlow} e"] = reader(gk, zk, 2 ** k, sel)
    # the four lifts that keep the lower line, alone
    keep = [e for e in lifts if conv(e["weak"][0, 1]).zero()]
    keepW = [mat(e["weak"]) for e in keep]
    commute = all(matmul(a, b) == matmul(b, a) for a in keepW for b in keepW)
    cyclic = []
    for a in keepW:
        powers, x = [], eye(2)
        for _ in range(4):
            x = matmul(x, a)
            powers.append(x)
        cyclic.append(all(any(p == b for p in powers) for b in keepW))
    res["the 4 charge-keeping lifts alone, code block"] = reader(
        [code3(g, ONE) for g in keepW], z3, 3, minus_e(CHARGE_THIRDS), lower_indices=(1,))
    subgroup = {"lifts_keeping_the_lower_line": len(keep), "pairwise_commuting": commute,
                "cyclic_generated_by_one_lift": any(cyclic)}

    # 3. controls the reader must resolve
    controls = {
        "changed charges (both weak levels read -e), code block": reader(gens3, z3, 3, minus_e(changed)),
        "changed charges, code x port address, recharting and booked permutation together": reader(
            [kron(c, p) for c, p in zip(gens3, P)], z36, 36, idx36(changed)),
    }
    galois = [mat(e["weak"].applyfunc(L.galois)) for e in gen_lifts]
    zS = mat(zlift["weak"].applyfunc(L.galois))
    controls["declared two-level record turned by the Galois conjugate of the weak block, code held"] = reader(
        [kron(s, I3) for s in galois], kron(zS, I3), 6, [3 * r + i for r in range(2) for i in minus_e(CHARGE_THIRDS)])

    expected = {
        "code block (upper, lower, double), declared recharting": (2, 1, 1, 0),
        "code x port address, recharting and booked permutation together": (24, 12, 12, 0),
        "code x port address, booked permutation only": (24, 24, 24, 0),
        "code x port address, declared recharting only": (24, 12, 12, 0),
        "2 weak stocks, total code charge -1 e": (2, 1, 1, 0),
        "the 4 charge-keeping lifts alone, code block": (2, 2, 1, 1),
    }
    for name, (a, b, c, d) in expected.items():
        r = res[name]
        assert (r["fixed_charge_dimension"], r["largest_invariant_dimension"],
                r["full_turn_plus_one_dimension"], r["full_turn_minus_one_dimension"]) == (a, b, c, d), (name, r)
    for name, r in res.items():
        if name.startswith(("2 weak", "3 weak")) and name != "2 weak stocks, total code charge -1 e":
            assert r["largest_invariant_dimension"] == 0, name
    assert controls["changed charges (both weak levels read -e), code block"]["full_turn_minus_one_dimension"] == 2
    assert subgroup == {"lifts_keeping_the_lower_line": 4, "pairwise_commuting": True,
                        "cyclic_generated_by_one_lift": True}

    result = {
        "release": RELEASE, "release_data_read": False, "seed": None,
        "inputs_sha256": digests(),
        "full_turn_z": z_check,
        "group_average_of_lower_projector_equals_half_identity": average,
        "one_cell_fillings": filling_check,
        "fixed_charge_reader": res,
        "charge_keeping_subgroup": subgroup,
        "controls": controls,
    }
    (HERE / "charge-average.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
