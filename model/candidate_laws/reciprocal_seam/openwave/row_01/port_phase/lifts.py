"""Test the electric identification of two representatives of a material phase."""

from collections import Counter
from fractions import Fraction
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_01.port_phase import measure as m

SHARES = tuple(map(Fraction, ("0", "1", "1/2", "1/4", "1/7")))
TURN = 2 * np.pi


def principal(matrix):
    upper = np.triu(np.angle(matrix), 1)
    upper[upper == -np.pi] = np.pi
    return upper - upper.T


def around(angles, faces):
    return np.array([sum(angles[e] for e in m.boundary(t)) for t in faces])


def branches(angles, faces, phi):
    residue = around(angles, faces) - phi
    k = np.rint(residue / TURN).astype(int)
    m.prior.close(residue, TURN * k)
    return k


def tree_lift(faces, k):
    """Return the edge lift in turns that moves all branch integers to face 0."""
    owner = {e: n for n, t in enumerate(faces) for e in m.boundary(t)}
    parent = {0: None}
    order = [0]
    for n in order:
        for i, j in m.boundary(faces[n]):
            child = owner[j, i]
            if child not in parent:
                parent[child] = n, i, j
                order.append(child)
    m.check(len(order) == len(faces), "disconnected surface")
    remaining = k.copy()
    lift = np.zeros((12, 12), dtype=int)
    for child in reversed(order[1:]):
        n, i, j = parent[child]
        lift[i, j] = remaining[child]
        lift[j, i] = -remaining[child]
        remaining[n] += remaining[child]
    return lift


def compare(groups, angles, faces, phi):
    total = around(angles, faces)
    k = branches(angles, faces, phi)
    failures = {}
    for a in SHARES:
        # Exact face condition and independently composed phases.
        equal = np.array([(a * int(t)).denominator == 1 for t in k])
        product = np.ones(len(faces), dtype=complex)
        edges = np.exp(1j * float(a) * angles)
        for n, t in enumerate(faces):
            for e in m.boundary(t):
                product[n] *= edges[e]
        ratio = product / np.exp(1j * float(a) * phi)
        m.check(np.array_equal(abs(ratio - 1) < 1e-10, equal), "face agreement")
        # Use both unrotated products on fresh copies. The arm through C
        # receives a real setting in radians per outward raw unit.
        f = np.array([float(3 * a), float(3 * (1 - a))])
        m.prior.close(sum(f), 3)
        for group in groups.values():
            for marker in (False, True):
                p = m.prior.read(
                    group, m.prior.I2, f, -f, phase=(total - phi) / 3, marker=marker
                )
                m.prior.close(p, 0.5 if marker else (1 + ratio.real) / 2)
        failures[str(a)] = int(sum(~equal))
    return dict(branches=dict(Counter(k.tolist())), failures=failures)


def replay():
    data = m.inputs()
    groups, _, _ = m.prior.branches(data["source"])
    record = {}
    for title in ("herald", "tilt"):
        for h in ("4", "5"):
            matrix, overlap = m.recover(data[title][h]["return_law"])
            alpha = principal(matrix)
            for chart, faces in m.surfaces(overlap).items():
                phi = np.angle(m.triples(matrix, faces))
                k = branches(alpha, faces, phi)
                lift = tree_lift(faces, k)
                shifted = alpha + TURN * lift
                m.prior.close(np.exp(1j * shifted), np.exp(1j * alpha))
                m.prior.close(branches(shifted, faces, phi), [sum(k)] + [0] * 19)
                record[f"{title}_{h}_{chart}"] = {
                    "principal": compare(groups, alpha, faces, phi),
                    "tree": compare(groups, shifted, faces, phi),
                }
    return record


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
