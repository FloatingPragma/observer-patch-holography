"""Modular lower and integer upper bounds for the 15-site sharp colour instrument."""

import argparse
import json

import numpy as np
from flint import fmpz_mat, nmod_mat

from .check import HERE, LEAF, TITLES, C, N, compare, physical, trees

P = 65537
I = 256
RESULT = HERE / "ranks.json"


def modrows(tree):
    assert I * I % P == P - 1

    def mat(i):
        z = np.eye(N, dtype="int64")
        for _, u, v in tree[1]:
            a, b = z[[u, v]]
            z[u], z[v] = (
                ((a + b) + i * (b - a)) * pow(2, -1, P) % P,
                ((a + b) + i * (a - b)) * pow(2, -1, P) % P,
            )
        return z

    F, G = mat(I), mat(-I)
    Z, Y = np.eye(N, dtype="int64"), np.eye(N, dtype="int64")
    rows = []
    waves = []
    for _ in range(211):
        rows.append(np.einsum("ij,ik->ijk", Y, Z).reshape(N, N * N) % P)
        waves.append(Z)
        Z = Z @ F % P
        Y = Y @ G % P
    return np.stack(rows), np.stack(waves)


def rank(a):
    return int(nmod_mat(a.tolist(), P).rank())


def plus(a):
    return np.vstack([np.eye(N, dtype="int64").ravel(), a.reshape(-1, N * N)])


def marked(S, b):
    masked = S[:, b].reshape(-1, N, N).copy()
    masked[:, b, :] = 0
    masked[:, :, b] = 0
    masked[:, b, b] = S[:, b, b * N + b]
    return masked.reshape(-1, N * N)


def stationary(tree):
    """Real diagonal responses of the Hermitian and skew parts of I,U,...,U^14."""
    x = np.eye(N, dtype=object)
    y = np.zeros_like(x)
    table = []
    for _ in range(N):
        for z in [x, y]:
            table.append([*np.diag(z), np.trace(z)])
        for _, i, j in tree[1]:
            a, b = x[[i, j]]
            c, d = y[[i, j]]
            x *= 2
            y *= 2
            x[i], x[j] = a + b + c - d, a + b - c + d
            y[i], y[j] = c + d - a + b, c + d + a - b
    W = np.array(table, dtype=object)
    return int(fmpz_mat(W[:, tree[2] + [N]].tolist()).rank())


def proof():
    both = []
    banks = []
    reports = {}
    coverage = set()
    for title, tree in zip(TITLES, trees(), strict=True):
        sites, edges, B = tree
        coverage.update(edges)
        _, layers = physical(tree)
        S, W = modrows(tree)
        banks.append(S)
        m = stationary(tree)
        h = rank(plus(S[:45, B]))
        assert h == N * (N - 1) + m == 216
        assert rank(W[:3, B].reshape(-1, N)) == N
        solo = {}
        for name in [C, LEAF]:
            b = sites.index(name)
            assert rank(W[:15, b]) == 15
            base = rank(plus(S[:, b]))
            joint = rank(plus(np.vstack([S[:196, b], marked(S, b)[1:29]])))
            assert base == 212 and joint == 225
            solo[str(name)] = {
                "unread_absent": base,
                "unread_optional": joint,
                "signed": 15,
            }
        reports[title] = {
            "sites": sites,
            "contacts": [[h, sites[i], sites[j]] for h, i, j in edges],
            "layers": layers,
            "boundary": [sites[b] for b in B],
            "solo": solo,
            "sharp_boundary": h,
            "stationary_rank": m,
            "three_signed": 15,
        }
        both.append(S[:16, B].reshape(-1, N * N))
        if title == "early":
            mark = marked(S, sites.index(C))[1]
    assert len(coverage) == 16
    Y = plus(np.vstack(both))
    assert rank(Y) == 224 and rank(np.vstack([Y, mark])) == 225
    local = {}
    for name in (C, LEAF):
        b = sites.index(name)
        A = plus(np.vstack([banks[0][:112, b], banks[1][1:112, b]]))
        probes = marked(banks[0], b)
        first = rank(np.vstack([A, probes[1]]))
        second = rank(np.vstack([A, probes[2]]))
        assert rank(A) == 224 and second == 225 and first == (225 if name == C else 224)
        local[str(name)] = {"unmarked": 224, "with_first": first, "with_second": second}
    return {
        "solo_two_trees": local,
        "manifest": compare.PIN,
        "central_sha256": compare.digest(compare.RUN / "catalogue/central.json"),
        "base": 1597150000,
        "modulus": P,
        "trees": reports,
        "two_tree_boundary": 224,
        "with_C_mark": 225,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    text = json.dumps(proof(), indent=2) + "\n"
    if cli.parse_args().check:
        assert RESULT.read_text() == text
        print("Colour sectors and exact ranks agree.")
    else:
        print(text, end="")
