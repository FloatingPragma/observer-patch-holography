"""Check the number-sector premise and a symmetry-respecting conversion on the native cell."""

import argparse
import gzip
import json
from itertools import product
from math import expm1, log, sin
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.orbital_line.acquire import (
    spectrum,
)


HERE = Path(__file__).resolve().parent
DIM = 6
EYE = np.eye(DIM**2)
ORB = np.eye(3)
ORDERS = tuple(sorted((a, b) for a, b in law.LABELLING for a, b in ((a, b), (b, a))))
N = np.add.outer(np.repeat([0, 1], 3), np.repeat([0, 1], 3)).ravel()
P = [np.diag((N == n).astype(float)) for n in range(3)]
D = [int(sum(N == n)) for n in range(3)]
SWAP = EYE.reshape(6, 6, 36).transpose(1, 0, 2).reshape(36, 36)


def equal(a, b, atol=2e-12):
    np.testing.assert_allclose(a, b, atol=atol, rtol=0)


def frame(a, b):
    u = a / np.linalg.norm(a)
    v = b - (b @ u) * u
    v /= np.linalg.norm(v)
    return np.stack([u, v, np.cross(u, v)], axis=1)


def rotations():
    v, w = law.port_vectors()
    a, b = ORDERS[0]
    base, conj = frame(v[a], v[b]), frame(w[a], w[b])
    out = []
    perms = set()
    for c, d in ORDERS:
        r = frame(v[c], v[d]) @ base.T
        s = frame(w[c], w[d]) @ conj.T
        perm = np.argmin(np.linalg.norm((v @ r.T)[:, None, :] - v, axis=2), axis=1)
        equal(v @ r.T, v[perm])
        equal(w @ s.T, w[perm])
        equal([np.linalg.det(r), np.linalg.det(s)], [1, 1])
        perms.add(tuple(perm))
        out.append((r, s))
    assert len(perms) == len(out) == 60
    assert all(tuple(np.array(p)[list(q)]) in perms for p in perms for q in perms)
    return out


def tensors(i, j):
    return np.outer(ORB[i], ORB[j]).ravel()


def traceless_symmetric():
    vec = [
        (tensors(i, j) + tensors(j, i)) / np.sqrt(2)
        for i, j in ((0, 1), (0, 2), (1, 2))
    ]
    vec.append((tensors(0, 0) - tensors(1, 1)) / np.sqrt(2))
    vec.append((tensors(0, 0) + tensors(1, 1) - 2 * tensors(2, 2)) / np.sqrt(6))
    return np.stack(vec, axis=1)


def pair_rotation(rotation):
    r, s = rotation
    single = np.zeros((6, 6))
    single[:3, :3], single[3:, 3:] = r, s
    return np.kron(single, single)


def seam_conversions(group):
    """Extend a reversible coupling from the stabilizer of one unordered seam to all thirty."""
    a, b = ORDERS[0]
    stabilizer = pair_rotation(group[ORDERS.index((b, a))])
    equal(stabilizer @ stabilizer, EYE)
    equal(stabilizer @ SWAP, SWAP @ stabilizer)
    # Resolve the source and target by both commuting involutions.
    coupling = np.zeros_like(EYE)
    multiplicities = []
    for parity in (1, -1):
        for rotation_sign in (1, -1):
            joint = ((EYE + parity * SWAP) @ (EYE + rotation_sign * stabilizer)) / 4
            bases = []
            for n in (1, 2):
                values, vec = np.linalg.eigh(P[n] @ joint @ P[n])
                bases.append(vec[:, values > 0.5])
            source, target = bases
            multiplicities.append([source.shape[1], target.shape[1]])
            coupling += target @ source[:, : target.shape[1]].T
    assert multiplicities == [[5, 4], [4, 2], [5, 1], [4, 2]]
    equal(coupling @ coupling.T, P[2])
    equal(coupling.T @ coupling @ P[1], coupling.T @ coupling)
    base = EYE - coupling.T @ coupling - P[2] + coupling - coupling.T
    equal(base @ base.T, EYE)
    equal(base @ P[0], P[0])
    equal(base @ SWAP, SWAP @ base)
    equal(base @ stabilizer, stabilizer @ base)
    out = {}
    for edge, rotation in zip(ORDERS, group, strict=True):
        g = pair_rotation(rotation)
        out[edge] = g @ base @ g.T
    for edge in ORDERS:
        equal(out[edge], out[edge[::-1]])
    # Check covariance on every seam, for each proper rotation, in the native port frames.
    v, _ = law.port_vectors()
    for rotation in group:
        g = pair_rotation(rotation)
        perm = np.argmin(
            np.linalg.norm((v @ rotation[0].T)[:, None, :] - v, axis=2), axis=1
        )
        for a, b in law.LABELLING:
            equal(g @ out[a, b] @ g.T, out[perm[a], perm[b]])
    return out, multiplicities


def conversion(group):
    """Construct the unique shared five in the site-symmetric 01 and 11 representations."""
    t = traceless_symmetric()
    coefficients = np.outer(np.arange(1, 6), np.arange(1, 10))
    h = np.zeros((5, 9))
    multiplicities = np.zeros(3)
    for r, s in group:
        mixed = np.kron(r, s)
        quad = t.T @ np.kron(s, s) @ t
        h += quad @ coefficients @ mixed.T / len(group)
        # Three targets allowed by site interchange: symmetric trace, traceless and alternating.
        multiplicities += (
            np.trace(mixed)
            * np.array([1, np.trace(quad), (np.trace(s) ** 2 - np.trace(s @ s)) / 2])
            / len(group)
        )
    equal(multiplicities, [0, 1, 0])
    h /= np.linalg.norm(h) / np.sqrt(5)
    equal(h @ h.T, np.eye(5))
    mixed_basis = np.stack(
        [
            (EYE[:, 6 * i + j + 3] + EYE[:, 6 * (j + 3) + i]) / np.sqrt(2)
            for i, j in product(range(3), repeat=2)
        ],
        axis=1,
    )
    target = EYE[:, N == 2] @ t
    a = target @ h @ mixed_basis.T
    initial, final = a.T @ a, a @ a.T
    equal(initial @ initial, initial)
    equal(final @ final, final)
    equal(initial @ final, 0)
    equal(SWAP @ a, a @ SWAP)
    for r, s in group:
        g = np.zeros((6, 6))
        g[:3, :3], g[3:, 3:] = r, s
        pair = np.kron(g, g)
        equal(pair @ a, a @ pair)
    # Rotation by pi/2 on the two shared subspaces, identity on their orthogonal complement.
    gate = EYE - initial - final + a - a.T
    equal(gate.T @ gate, EYE)
    equal(gate @ P[0], P[0])
    return gate


def table(operators):
    """Tracial preparations, terminal number bins, rows indexed by the input number."""
    equal(sum(k.conj().T @ k for k in operators), EYE)
    return np.array(
        [
            [
                sum(np.linalg.norm(k[np.ix_(N == m, N == n)]) ** 2 for k in operators)
                / D[n]
                for m in range(3)
            ]
            for n in range(3)
        ]
    )


def acquire():
    group = rotations()
    gate = conversion(group)
    edge_gates, stabilizer_dimensions = seam_conversions(group)
    seam_tables = []
    native, exchange, converted = [], [], []
    for edge in ORDERS:
        # spectrum() verifies the orbital pump / 3-turn analyzer on both sectors of this orientation.
        spectrum(edge)
        for contrast in law.CONTRAST_RANGE:
            pair = law.pair_kraus(law.seam_kraus(edge, contrast))
            native.append(table(pair))
            exchange.append(
                table(
                    [np.sqrt(0.75) * k for k in pair] + [0.5 * SWAP @ k for k in pair]
                )
            )
            control = gate if contrast else EYE
            converted.append(table([control @ k for k in pair]))
            local = edge_gates[edge] if contrast else EYE
            seam_tables.append(table([local @ k for k in pair]))
    identity = np.eye(3)
    alt = np.array([[1, 0, 0], [0, 13 / 18, 5 / 18], [0, 5 / 9, 4 / 9]])
    equal(native, np.stack([identity] * len(native)))
    equal(exchange, np.stack([identity] * len(exchange)))
    equal(converted, np.stack([identity, alt] * len(ORDERS)))
    local_alt = np.array([[1.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.0, 1.0, 0.0]])
    equal(seam_tables, np.stack([identity, local_alt] * len(ORDERS)))
    # Small coherent error demonstrates why a union bound for unmonitored intermediate totals fails.
    m, angle = 150, 0.001
    single, final = sin(angle) ** 2, sin(m * angle) ** 2
    assert m * single < final <= m * m * single
    # Prospective independent trials, *not* simulated counts. Bonferroni for two independent panels.
    forecast = {}
    for starts in (2**24, 2**30, 2**32):
        p = -expm1(log(0.01 / (2 * 2 * len(native))) / starts)
        forecast[str(starts)] = {
            "zero_error_upper_each": p,
            "unmonitored_150_loss_upper": min(1, m * m * max(D) * p),
        }
    previous = HERE.parent / "orbital_line" / "records.json.gz"
    with gzip.open(previous, "rt") as f:
        optical = json.load(f)
    counts = []
    for lab in optical["labs"]:
        stop = lab["stops"][str(m)]
        original = sum(
            k
            for word, k in enumerate(stop["all_original_words"])
            if word.bit_count() == 1
        )
        output = {}
        for label, arm in stop["arms"].items():
            vote = arm["single_observer_verdict"]
            seen = sum(sum(v[:12]) for v in vote)
            home = sum(v[j] for j, v in enumerate(vote))
            output[label] = {
                "agreed_single": seen,
                "at_launch": home,
                "incomplete": sum(v[13] for v in vote),
            }
        counts.append(
            {"seed": lab["seed"], "original_singles": original, "arms": output}
        )
    return {
        "class": "Exact finite channel effects and prospective count budgets",
        "dimensions": D,
        "group_order": len(group),
        "settings": len(native),
        "tested_service_contrasts": list(law.CONTRAST_RANGE),
        "bookings": m,
        "intertwiner_multiplicities_mixed_to_11_by_target": {
            "scalar": 0,
            "quadrupole": 1,
            "alternating": 0,
        },
        "edge_stabilizer_multiplicities_source_target": stabilizer_dimensions,
        "transition_tables_input_then_output": {
            "native_both_settings": identity.tolist(),
            "quarter_exchange_both_settings": identity.tolist(),
            "equivariant_conversion_idle": identity.tolist(),
            "equivariant_conversion_active": alt.tolist(),
            "seam_covariant_conversion_idle": identity.tolist(),
            "seam_covariant_conversion_active": local_alt.tolist(),
        },
        "coherent_small_rotation_control": {
            "angle": angle,
            "single_loss": single,
            "unmonitored_final_loss": final,
            "union_of_individually_observed_losses": m * single,
            "unmonitored_upper": m * m * single,
        },
        "forecast_if_zero_errors_two_meters_familywise_99_percent": forecast,
        "prior_optical_start_counts": counts,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = acquire()
    target = HERE / "records.json"
    if args.write:
        target.write_text(
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
    else:
        assert data == json.loads(target.read_text())
    print(
        "120 pair settings, 60 cell rotations, two tracial challenge preparations; "
        "native leakage 0, active reversible conversions 5/18 and 9/18"
    )


if __name__ == "__main__":
    main()
