"""Recover a common degree-two angular dictionary from two registered probe triples."""

import argparse
import json

import numpy as np
import sympy as sy

from .rail_caps import ACTIVE
from .rail_motion import prefix, read
from .rail_pool import QUESTIONS, exact
from .rail_response import HERE, Cut, decode, digest, encode

ORDERS = (0, 1, 1, 1, 2, 2, 2, 2, 2)


def simplify(a):
    return a.applyfunc(sy.expand)


def inv(a):
    return a.to_DM(extension=True).to_field().inv().to_Matrix()


def harmonic(axes, ports):
    dipoles = ports[:, axes[:3]]
    quad = ports[:, axes[:5]].applyfunc(lambda x: sy.expand((3 * x * x - 1) / 2))
    Y = sy.ones(12, 1).row_join(dipoles).row_join(quad)
    H = sy.diag(sy.eye(1), dipoles[axes[:3], :] / 3, quad[axes[:5], :] / 5)
    assert simplify(Y.T * Y) == 12 * H
    return Y, H


def centres(c, edges):
    refs = []
    for edge in edges[10:]:
        f = c.graph.index[tuple(edge)]
        assert f in c.inner
        ids = [c.homes.index(i) for i, j in c.graph.boundary[f] if i in c.homes]
        refs.append(ids)
    return refs


def weights(X, axes, refs, tree):
    """Linear moments of four reference positions. Quadrupole differences on the tree."""
    projections = 2 * X[:, axes]
    B = sy.ones(4, 4)
    for i, row in enumerate(refs):
        B[i, 1:] = sy.ones(1, len(row)) * projections[row, :3] / len(row)

    def q(i):
        return projections[i, :].applyfunc(
            lambda w: sy.expand(w**2 - X[i, :].dot(X[i, :]) / 3)
        )

    moments = [q(i) for i in range(11)]
    D = sy.Matrix.vstack(*[moments[j] - moments[i] for i, j in tree])
    assert (D * sy.ones(6, 1)).is_zero_matrix
    return simplify(B), simplify(D)


def atlas(c, name, cap, pool):
    arm = pool["arms"][name]
    axes = list(QUESTIONS[name]) + list(QUESTIONS["Q" if name == "P" else "P"])
    ports = exact(np.array(pool["probes"]))
    Y, H = harmonic(axes, ports)
    tree = read("rail_reroot")["edges"]
    X = sy.Matrix(prefix(tree)) * ports[arm["recovered"], :] / 2
    assert [list(map(str, row)) for row in simplify(X * X.T).tolist()] == arm["gram"]
    refs = centres(c, cap["ordered_edges"])
    B, D = weights(X, axes, refs, tree)
    project = decode(cap["static_projection"])
    Z = sy.zeros(14, 9)
    Z[:10, 4:] = D[:, :5]
    Z[10:, :4] = B
    M = simplify(project * Z)
    det = [sy.expand(a.det(method="domain-ge")) for a in (B, M[:5, 4:])]
    assert all(sy.simplify(x) != 0 for x in det)
    # Reading only each step's direction loses rank, even with every port.
    differences = sy.Matrix.vstack(*[X[j, :] - X[i, :] for i, j in tree])
    local = simplify((2 * differences).applyfunc(lambda x: x * x - sy.Rational(1, 3)))
    assert simplify(project[:5, :10] * local).to_DM(extension=True).rank() == 3
    # Harmonic profiles at the twelve native launch bearings in a shared convention.
    L = simplify(Y * inv(M))
    W = simplify(Y * inv(H) * M.T)
    assert simplify(L.T * W) == 12 * sy.eye(9)
    # Use opposite scan orders. Each side holds out three angular samples.
    order = list(range(12)) if name == "P" else list(reversed(range(12)))
    kept = [order[j] for j in Y[order, :].T.to_DM(extension=True).rref()[1]]
    assert len(kept) == 9
    recover = simplify(Y * inv(Y[kept, :]))
    assert simplify(recover * L[kept, :]) == L and simplify(recover * W[kept, :]) == W
    # Verify the whole reciprocal and direct charts for every lag in condensed form.
    for m in cap["responses"]:
        K = decode(m)
        R = K[list(ACTIVE), list(ACTIVE)]
        assert project.T * R * project == K
    return {
        "axes": axes,
        "face_homes": refs,
        "monopole_dipole_det": str(det[0]),
        "quadrupole_det": str(det[1]),
        "selected": kept,
        "weights": encode(Z),
        "interpolation": encode(recover),
    }, (Y, H, M, L, W)


def make(mount=False):
    c = Cut(mount)
    cap, pool = read("rail_caps"), read("rail_pool")
    assert (
        c.meta["manifest_sha256"]
        == cap["source"]["manifest_sha256"]
        == pool["source"]["manifest_sha256"]
    )
    c.meta["inputs"].update(
        {
            f: digest(HERE / f)
            for f in ("rail_caps.json", "rail_pool.json", "rail_reroot.json")
        }
    )
    p, (A, G, M, L, W) = atlas(c, "P", cap, pool)
    q, (B, H, N, U, V) = atlas(c, "Q", cap, pool)
    assert L == U and W == V
    transition = simplify(inv(M) * N)
    assert (
        simplify(A * transition) == B and simplify(transition.T * G * transition) == H
    )
    assert all(
        not transition[i, j]
        for i in range(9)
        for j in range(9)
        if ORDERS[i] != ORDERS[j]
    )
    return {
        "scope": "2a to 2b. Calibrated trit ruler and supplied moment filters. Common origin G. No identification of a material or proper optical radius.",
        "source": c.meta,
        "angular_degrees": ORDERS,
        "arms": {"P": p, "Q": q},
        "transition": encode(transition),
        "early": encode(L),
        "late_dual": encode(W),
        "same_angular_profiles": True,
        "link_direction_control_rank": 3,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
