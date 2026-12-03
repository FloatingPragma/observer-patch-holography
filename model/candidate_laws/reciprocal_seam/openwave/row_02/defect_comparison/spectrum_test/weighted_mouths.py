"""Fit detector gains on three native ports and predict the readout with one port masked."""
import argparse
import hashlib
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
import sympy as sp

from model.executable_model import carrier
from .work_spectrum import LEPTONS, REFERENCE

HERE = Path(__file__).resolve().parent
PORTS = (0, 2, 8)
W = sp.Symbol("w")


def registered_gram():
    raw = (HERE / "family-band.json").read_bytes()
    band = json.loads(raw)
    if tuple(band["registered_mouths_by_slot"][0]) != PORTS or band["band_rank"] != 3:
        raise ValueError("Registered port ordering or selected band changed")
    adjacency = sp.Matrix(carrier.cell().adjacency().toarray().astype(int))
    identity, r = sp.eye(12), sp.sqrt(5)
    # Restrict the previously registered +sqrt(5) spectral projector to its three mouths.
    numerator = (adjacency - 5 * identity) * (adjacency + identity) * (adjacency + r * identity)
    g = (numerator.extract(PORTS, PORTS) / ((r - 5) * (r + 1) * 2 * r)).applyfunc(sp.simplify)
    minors = {g.extract(ij, ij).det() for ij in combinations(range(3), 2)}
    if set(g.diagonal()) != {sp.Rational(1, 4)} or minors != {sp.Rational(1, 20)}:
        raise ValueError("Native diagonal responses or two-mouth minors changed")
    known = next(row for row in band["all_possible_three_mouths"] if row["representative_ports"] == list(PORTS))
    equal_levels = {sp.sympify(k["value"]): k["multiplicity"] for k in known["dimensionless_response_levels"]}
    x = sp.Symbol("x")
    equal_polynomial = sp.prod((x - val)**n for val, n in equal_levels.items())
    if sp.simplify(g.charpoly(x).as_expr() - equal_polynomial) != 0:
        raise ValueError("Registered equal-mouth spectrum differs")
    return g, hashlib.sha256(raw).hexdigest()


def inverse_polynomial(masses, g):
    # trace, two-by-two principal minor sum and determinant of sqrt(D) G sqrt(D).
    total = sum(masses) / g[0, 0]
    pairs = sum(a * b for a, b in combinations(masses, 2)) / g[:2, :2].det()
    triple = sp.prod(masses) / g.det()
    return W**3 - total * W**2 + pairs * W - sp.simplify(triple)


def positive_roots(polynomial):
    roots = sp.nroots(polynomial, n=40, maxsteps=200)
    if not all(root.is_real and root > 0 for root in roots):
        raise ValueError("Three distinct positive settings were required")
    return sorted(roots)


def interval(values, decimal_places=7):
    unit = 10**decimal_places
    return (sp.floor(min(values) * unit) / unit, sp.ceiling(max(values) * unit) / unit)


def two_mouth_response(u, v):
    tr, minor = (u + v) / 4, u * v / 20
    gap = sp.sqrt(tr**2 - 4 * minor)
    return ((tr - gap) / 2, (tr + gap) / 2)


def build():
    g, pin = registered_gram()
    reference = [(sp.Rational(m), sp.Rational(e)) for m, e in LEPTONS.values()]
    masses = [m for m, _ in reference]
    central = positive_roots(inverse_polynomial(masses, g))
    input_windows = [(m - e, m + e) for m, e in reference]
    polys = [inverse_polynomial(target, g) for target in product(*input_windows)]
    corner_roots = [positive_roots(p) for p in polys]
    weight_box = [interval(at_rank) for at_rank in zip(*corner_roots, strict=True)]
    # At fixed w the polynomial is separately affine in each target mass.
    # Its extrema over the rectangular input windows occur at corners. Exact
    # strict opposite signs in disjoint brackets certify all three roots.
    for i, (lo, hi) in enumerate(weight_box):
        direction = (-1)**i
        if lo <= 0 or (i and weight_box[i - 1][1] >= lo):
            raise ValueError("Weight intervals overlap or reach zero")
        for p in polys:
            if sp.sign(p.subs(W, lo)) != -direction or sp.sign(p.subs(W, hi)) != direction:
                raise ValueError("Exact root bracket failed at a quoted-window corner")
    d = np.diag(np.sqrt([float(w) for w in central]))
    checked = np.linalg.eigvalsh(d @ np.array(g, dtype=float) @ d)
    if np.max(np.abs(checked - np.array(masses, dtype=float))) > 1e-8:
        raise ValueError("Direct full-meter readout did not recover the central inputs")
    masks = []
    for masked in range(3):
        i, j = [k for k in range(3) if k != masked]
        energies = two_mouth_response(central[i], central[j])
        # Each retained positive rank-one term is increasing with its own
        # strength in Loewner order; both ordered nonzero eigenvalues follow.
        low = two_mouth_response(weight_box[i][0], weight_box[j][0])
        high = two_mouth_response(weight_box[i][1], weight_box[j][1])
        bounds = [interval(v, 7) for v in zip(low, high, strict=True)]
        gated = d.copy()
        gated[masked, masked] = 0
        actual = np.linalg.eigvalsh(gated @ np.array(g, dtype=float) @ gated)
        if not np.allclose(actual, [0, *(float(e) for e in energies)], atol=1e-8, rtol=0):
            raise ValueError("Independent masked-matrix diagonalization failed")
        masks.append({
            "masked_port": PORTS[masked],
            "response_levels_MeV_including_null": [0, *(round(float(e), 10) for e in energies)],
            "nonzero_level_enclosures_over_input_windows_MeV": [[float(a), float(b)] for a, b in bounds],
        })
    return {
        "carrier": "rank-three sqrt(5) band of one registered 12-port cell",
        "source_family_band_sha256": pin, "ports": list(PORTS),
        "target_central_values_and_quoted_errors_MeV": LEPTONS, "target_source": REFERENCE,
        "scope": "Gain added at each mouth in MeV per dimensionless occupation unit, zero common baseline. All three charged-lepton masses are fit inputs. The masks change the apparatus while keeping these fitted gains fixed.",
        "gram": [[str(g[i, j]) for j in range(3)] for i in range(3)],
        "gram_determinant": str(sp.simplify(g.det())),
        "weight_equation": "w^3 - 4 sum(m_i) w^2 + 20 sum_{i<j}(m_i m_j) w - product(m_i)/det(G) = 0",
        "ordering_convention": "Increasing weight on ports 0, 2, 8. Full-meter eigenvalues permit six assignments.",
        "weights_MeV_at_central_targets": [round(float(w), 10) for w in central],
        "weight_enclosures_over_input_windows_MeV": [[float(a), float(b)] for a, b in weight_box],
        "uncertainty_scope": "Rectangular product of the three quoted individual errors. Signs at its eight corners certify enclosures throughout that box. No joint confidence level is assumed.",
        "direct_eigenvalue_agreement_tolerance_MeV": 1e-8,
        "predeclared_mask": 8,
        "masked_settings": masks,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    deposit = json.dumps(build(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        if (HERE / "weighted-mouths.json").read_text() != deposit:
            raise SystemExit("Weighted-mouth receipt differs")
        print("Verified positive weights, exact input boxes and three independent-setting readouts.")
    else:
        print(deposit, end="")
