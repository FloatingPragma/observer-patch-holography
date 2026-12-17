"""Can a single launch give the same unknown incoming waveform at two distinct taps?"""

import json
from itertools import combinations, product

import sympy as sy
from flint import nmod_mat

from .rail_caps import ACTIVE, HERE, decode, digest, read
from .rail_witness import PRIME, tables


def tables11():
    names, T, _ = tables()
    extra = read("rail_extension")["returns"]
    K = [decode(extra[str(n)]["table"])[:, list(ACTIVE)] for n in (10, 11)]
    matrices = [sy.Matrix.vstack(U, K[0][j, :], K[1][j, :]) for j, U in enumerate(T)]
    assert matrices[2] == matrices[3]
    return names, matrices


def modular(A, p=PRIME):
    return [[int(t.p) * pow(int(t.q), -1, p) % p for t in row] for row in A.tolist()]


def pair_certificate(invA, u, B, v):
    # For By=lambda Ay one needs My=lambda y, then w y=0.
    M = invA * B
    w = v - u * M
    rows = []
    for _ in range(9):
        rows.extend(w.tolist())
        w = w * M
    return int(nmod_mat(rows, invA.modulus()).det())


def scan(names, T, p=PRIME):
    slots = {}
    singular = []
    for i, U in enumerate(T):
        t = modular(U, p)
        for omit in range(11):
            r = t[:omit] + t[omit + 1 :]
            A = nmod_mat(r[:9], p)
            v = nmod_mat(r[9:], p)
            if int(A.det()) == 0:
                singular.append((i, omit))
                continue
            slots[i, omit] = A, v, A.inv()
    if singular:
        return singular, {}, []
    certificates = {}
    missed = []
    for i, j in combinations(range(14), 2):
        if (i, j) == (2, 3):
            continue
        dots = []
        for a, b in product(range(11), repeat=2):
            _, u, invA = slots[i, a]
            B, v, _ = slots[j, b]
            w = pair_certificate(invA, u, B, v)
            if not w:
                missed.append((i, j, a, b))
            dots.append(w)
        certificates[names[i] + "-" + names[j]] = dots
    return [], certificates, missed


def make():
    names, T = tables11()
    singular, cert, bad = scan(names, T)
    assert not singular and not bad and len(cert) == 90
    # Each choice of nine dates is invertible, giving a real alias on any two traces.
    ranks = {}
    increments = []
    for name, U in zip(names, T, strict=True):
        rows = modular(U)
        ranks[name] = [
            int(nmod_mat([rows[j] for j in idx], PRIME).det())
            for idx in combinations(range(11), 9)
        ]
        assert all(ranks[name])
        r = modular(U[1:, :] - U[:-1, :])
        A = nmod_mat(r[:9], PRIME)
        increments.append((A, nmod_mat(r[9:], PRIME), A.inv()))
    offset = {}
    for i, j in combinations(range(14), 2):
        _, u, invA = increments[i]
        B, v, _ = increments[j]
        c = pair_certificate(invA, u, B, v)
        assert bool(c) == ((i, j) != (2, 3))
        if c:
            offset[names[i] + "-" + names[j]] = c
    return {
        "scope": "2a to 2b. One fixed real launch in nine signed directions and two single-link receivers. Unknown waveform and gain. Ten ordered common marks drawn separately from eleven visits. No identification of an absolute date or physical rate.",
        "source": read("rail_extension")["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_extension.json",
                "rail_caps.json",
                "rail_layers.json",
                "rail_ninth.json",
            )
        },
        "modulus": PRIME,
        "all_nine_det_residues": ranks,
        "pairs": len(cert),
        "tested_alignments": sum(map(len, cert.values())),
        "offset_free_residues": offset,
        "duplicate": ["BC", "CD"],
        "row_order": "Receiver one omitted date 1 to 11 in outer loop, receiver two omitted date 1 to 11 in inner loop",
        "ordered_ten_residues": cert,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
