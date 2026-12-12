"""Verify the source result in loop coordinates and by direct coherent overlaps."""

from pathlib import Path
from fractions import Fraction as Q
import json
import numpy as np
import sympy as sp
from scipy.linalg import sqrtm
from matched import panel, need

here = Path(__file__).parent
a = json.loads((here / "source_span.json").read_text())
b = json.loads((here / "same_lines.json").read_text())
setup, _, _, _, labels, _, K, active, j = panel()
need(
    a["manifest"] == b["manifest"] == setup["manifest_sha256"] and len(K) == 103,
    "Calibration",
)
# Distinct degree factorization through gcd with x^(p^n)-x.
x = sp.Symbol("x")
f = sp.Poly.from_list(a["component"]["coefficients"], gens=x)
need(
    sp.Matrix(K).charpoly(x).as_expr()
    == (f * sp.Poly((x - 6) * (x - 7) * (x - 8), x)).as_expr(),
    "Component polynomial",
)


def mod_power(h, prime, q):
    result = h
    for digit in bin(prime)[3:]:
        result = (result * result) % q
        if digit == "1":
            result = (result * h) % q
    return result


for prime in (5, 19):
    q = f.set_modulus(prime)
    z = sp.Poly(x, x, modulus=prime)
    h = z
    found = []
    for n in range(1, 15):
        h = mod_power(h, prime, q)
        m = q.gcd(h - z).degree() - sum(d for d in found if n % d == 0)
        need(m % n == 0, "Distinct degrees")
        found.extend([n] * (m // n))
    # Verify remaining factor by Frobenius powers via modular squaring.
    deg = 100 - sum(found)
    need(found + [deg] == a["component"]["reductions"][str(prime)], "Degrees")
    for n in range(15, deg + 1):
        h = mod_power(h, prime, q)
        need(
            q.gcd(h - z).degree() == sum(d for d in found + [deg] if n % d == 0),
            "Frobenius",
        )
nu = sqrtm(K - K @ K / 36).real
U = np.eye(103) - K / 18 - 1j * nu / 3
G = np.linalg.solve(4 * nu, K)
W = sqrtm(G).real
c = np.array(b["weights"]) @ np.array([1, 1j])
p = W[j] / np.linalg.norm(W[j])
q = W @ c
pair = np.stack([p, q], axis=1)
need(np.linalg.norm(pair.conj().T @ pair - np.eye(2)) < 1e-11, "Orthogonal")
power = np.eye(103)
for n in range(103):
    R = pair.conj().T @ power @ pair
    need(abs(R[0, 0] - R[1, 1]) < 1e-11, "Equal lines")
    if n == 27:
        need(
            np.allclose(
                np.linalg.svd(R, compute_uv=False), b["gains"], atol=1e-11, rtol=0
            ),
            "Mixing",
        )
    power = U @ power
local = [b["faces"].index(i) for i in [67, 68, 143]]
for t, rows in zip(a["local"]["delays"], a["local"]["returns"]):
    T = (K @ np.linalg.matrix_power(U, t)).real
    need(
        np.linalg.norm(
            T[np.ix_(local, local)]
            - np.array([[float(Q(y)) for y in row] for row in rows])
        )
        < 1e-10,
        "Rim signs",
    )
# Use all signed coherent routes without a series expansion.
Z = np.vstack([W, -W])
coeff = np.r_[c, -c] * np.exp(np.linalg.norm(Z, axis=1) ** 2 / 2)
coeff /= sum(abs(coeff))
overlap = np.exp(-np.linalg.norm(Z[:, None, :] - Z[None, :, :], axis=2) ** 2 / 2)
prob = np.vdot(coeff, overlap @ coeff).real
need(abs(prob - b["success"]) < 1e-12, "Selection")
v = Z.T @ (coeff * np.exp(-np.linalg.norm(Z, axis=1) ** 2 / 2))
need(abs(np.vdot(v, v).real / prob - b["conditional_single"]) < 1e-11, "One")
settings = json.loads((here / "acceptance.json").read_text())["settings"]
rates = []
for t in [13, 49]:
    H = W[active] @ np.linalg.matrix_power(U, t) @ Z.T / 3
    for tt, face, ref in settings:
        if tt != t:
            continue
        i, jj = labels.index(face), labels.index(ref)
        a1, a2 = H[jj, j], -H[i, j]
        d = np.array([-1, 1, -2, 2])
        rows = (d[:, None, None] * H[[i, jj]][None, :, :]).reshape(8, -1)
        norm = np.kron(d**2, np.diag(G)[[active[i], active[jj]]] / 9)
        alpha = np.kron([8, -8, -1, 1], [a1, a2]) * np.exp(norm / 2)
        alpha /= sum(abs(alpha))
        vacuum = np.exp(
            -norm[:, None] / 2 - np.linalg.norm(Z, axis=1)[None, :] ** 2 / 2 - rows
        )
        rates.append(abs(alpha @ vacuum @ coeff) ** 2 / prob)
need(abs(sum(rates) - b["sum_rates"]) < 1e-11, "Receiver sum")
need(
    np.array_equal(
        np.random.default_rng(b["seed"]).binomial(b["trials"], rates), b["counts"]
    ),
    "Detection counts",
)
print(prob, np.vdot(v, v).real / prob, sum(rates))
