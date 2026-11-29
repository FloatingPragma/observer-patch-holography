"""Search for a preserved spinor boundary in four physical Mamenas–Visser qutrits."""

import argparse
import json
import math
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from ..coherent_ring.measure import align_source

HERE = Path(__file__).resolve().parent
SEEDS = (742061, 742067)
SHOTS = 2**21
WORD = (0, 1, 2, 2, 1, 0)
NEIGHBOUR = ((0, 1), (1, 0), (1, 2), (2, 1))


def sym(wave, bond):
    return (wave + wave.swapaxes(bond, bond + 1)) / 2


def spin_two(wave, bond):
    """Symmetric traceless Cartesian two-vector tensor; spectator axes retained."""
    pair = np.moveaxis(wave, (bond, bond + 1), (0, 1))
    traced = np.einsum("ii...->...", pair)
    singlet = np.einsum("ij,...->ij...", np.eye(3) / 3, traced)
    return sym(wave, bond) - np.moveaxis(singlet, (0, 1), (bond, bond + 1))


def physical_domain():
    # The physical angular meter defines the common nullspace independently of the boundary ansatz.
    physical = np.eye(81).reshape(3, 3, 3, 3, 81)
    constraints = np.concatenate(
        [spin_two(physical, e).reshape(81, 81) for e in range(3)]
    )
    _, values, vh = np.linalg.svd(constraints, full_matrices=False)
    basis = vh[values < 1e-10].conj().T
    if basis.shape != (81, 4):
        raise ValueError(
            "The four-site angular domain does not have two boundary indices."
        )
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    pauli = [x, y, z]
    roots = []
    for m in (np.eye(2), x, y, z):
        psi = [
            np.trace(m @ pauli[a] @ pauli[b] @ pauli[c] @ pauli[d]) / 2
            for a, b, c, d in product(range(3), repeat=4)
        ]
        roots.append(psi)
    vectors = np.array(roots).T
    grams = vectors.conj().T @ vectors
    np.testing.assert_allclose(grams, np.diag(np.diag(grams)), rtol=0.0, atol=1e-13)
    canonical = vectors / np.linalg.norm(vectors, axis=0)
    np.testing.assert_allclose(
        canonical @ canonical.conj().T, basis @ basis.conj().T, rtol=0.0, atol=1e-12
    )
    return canonical, [int(round(v.real)) for v in np.diag(grams)], float(values[-5])


def exact_witness(basis):
    columns = basis.reshape(3, 3, 3, 3, 4)
    sum_effect = np.zeros((4, 4), complex)
    controls = np.zeros((4, 4), complex)
    per_bond = []
    for first, other in NEIGHBOUR:
        acted = spin_two(sym(columns, first), other).reshape(81, 4)
        effect = acted.conj().T @ acted
        per_bond.append(effect.diagonal().real.round(12).tolist())
        sum_effect += effect / len(NEIGHBOUR)
        monitored = spin_two(columns - spin_two(columns, first), other).reshape(81, 4)
        controls += monitored.conj().T @ monitored / len(NEIGHBOUR)
    np.testing.assert_allclose(
        sum_effect, np.diag(np.diag(sum_effect)), rtol=0.0, atol=1e-12
    )
    np.testing.assert_allclose(controls, 0, rtol=0.0, atol=1e-12)
    return per_bond, sum_effect.diagonal().real


@cache
def turn(edge):
    return mv.seam_kraus(edge, math.sqrt(2))[0][:3, :3]


def on_site(psi, operator, site):
    return np.moveaxis(np.tensordot(operator, psi, axes=(1, site)), 0, site)


def enumerate_release(psi, ports, basis):
    prefixes, leaves = {}, {}

    def visit(wave, code, weight):
        depth = len(code)
        if depth == len(WORD):
            inside = np.linalg.norm(basis.conj().T @ wave.ravel()) ** 2
            leaves[code] = [weight, min(1.0, float(inside))]
            return
        edge = WORD[depth]
        self_plus = []
        for site in (edge, edge + 1):
            rows = np.moveaxis(wave, site, 0).reshape(3, -1)
            rho = rows @ rows.conj().T
            self_plus.append(min(1.0, (1.0 + np.vdot(rho, rho).real) / 2))
        even = sym(wave, edge)
        odd = wave - even
        plus, minus = (np.vdot(v, v).real for v in (even, odd))
        prefixes[code] = [*self_plus, plus]
        if plus > 1e-13:
            visit(even / math.sqrt(plus), code + "P", weight * plus)
        if minus > 1e-13:
            quiet = (1 - self_plus[0]) * (1 - self_plus[1])
            if quiet > 1e-13:
                visit(odd / math.sqrt(minus), code + "H", weight * minus * quiet)
            u = turn((ports[edge], ports[edge + 1]))
            active = on_site(on_site(odd / math.sqrt(minus), u, edge), u, edge + 1)
            visit(active, code + "T", weight * minus * (1 - quiet))

    visit(psi, "", 1.0)
    np.testing.assert_allclose(
        sum(x[0] for x in leaves.values()), 1.0, rtol=0.0, atol=1e-12
    )
    return prefixes, leaves


def run():
    tag, admission, stops, ring, core, host, _, _, _ = align_source()
    ports = tuple(int(p) for p in ring[:4])
    basis, grams, gap = physical_domain()
    positions, witness = exact_witness(basis)
    start = np.einsum("i,j,k,l->ijkl", core, host, host, host)
    prefix, leaves = enumerate_release(start, ports, basis)
    initial = np.linalg.norm(basis.conj().T @ start.ravel()) ** 2
    probability = sum(mass * inside for mass, inside in leaves.values())
    census = {"tag refused": 1 - admission, "hub retained": admission / 2}
    for name, (mass, inside) in sorted(leaves.items()):
        census[name + "/verified"] = admission / 2 * mass * inside
        census[name + "/outside"] = admission / 2 * mass * (1 - inside)
    weights = np.maximum(list(census.values()), 0)
    np.testing.assert_allclose(weights.sum(), 1.0, rtol=0.0, atol=1e-12)
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        counts = rng.multinomial(SHOTS, weights / weights.sum())
        banks = []
        for chance in witness:
            n = int(rng.binomial(SHOTS, chance))
            banks.append({"native": [n, SHOTS - n], "spin_two_filter": [0, SHOTS]})
        labs.append(
            {
                "seed": seed,
                "release_counts": dict(zip(census, map(int, counts), strict=True)),
                "prior_domain_two_contact_banks": banks,
            }
        )
    return {
        "candidate": "Mamenas–Visser Q=0, retained comparison outputs",
        "source": {
            "charged_tag": int(tag),
            "source_stops": stops,
            "survival": admission,
            "donation_probability_if_admitted": 0.5,
            "four_port_path": ports,
        },
        "model_probabilities": {
            "domain_dimension": 4,
            "boundary_gram_diagonal": grams,
            "minimum_nonzero_constraint_singular_value": round(gap, 12),
            "native_verified_domain_then_plus_and_adjacent_spin_two": witness.round(
                12
            ).tolist(),
            "by_ordered_bond_pair": positions,
            "angular_filter_control": [0] * 4,
            "charged_initial_domain_probability": round(float(initial), 12),
            "charged_six_offer_domain_probability": round(float(probability), 12),
            "number_of_reachable_six_contact_words": len(leaves),
            "highest_conditional_final_probability": round(
                max(p for _, p in leaves.values()), 12
            ),
        },
        "words": {
            "bond_order": WORD,
            "decision": "P crossed plus, H crossed minus on both self minuses, T crossed minus and at least one self plus",
            "conditional_prefix_AAplus_BBplus_ABplus": {
                k: np.round(v, 12).tolist() for k, v in prefix.items()
            },
            "leaves_mass_and_verified_probability": {
                k: np.round(v, 12).tolist() for k, v in leaves.items()
            },
        },
        "joint_event_sampling_99_radius": round(
            math.sqrt(math.log(2 * 16 / 0.01) / (2 * SHOTS)), 12
        ),
        "shots_per_bank": SHOTS,
        "labs": labs,
    }


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    save = args.parse_args().write
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if save:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("The boundary-doublet receipt differs.")
    print(
        "Reproduced the four-site domain, adjacent spin-two witness and two public release banks."
    )
