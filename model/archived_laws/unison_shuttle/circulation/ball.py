"""Conditional tetrahedral filling of the L1 directions, at unit circumradius.

Cone each triangular home to the origin. Retain only radial edges for
Whitney 1-forms and internal faces for Raviart–Thomas (RT0) fluxes.
Thus the outer tangential and normal traces respectively vanish.
These constraints and the Euclidean metric are supplied by the chart.
"""

import numpy as np

from ...chime import memory
from ...unison_loom import balance
from ..rest.distance import chart


def mass(values, volume, ids, size):
    """Exact affine products. Integral of λ_i λ_j is V (1 + δ_ij)/20."""
    sums = values.sum(axis=1)
    gram = np.einsum("tkic,tkjc->tij", values, values) + sums @ sums.transpose(0, 2, 1)
    matrix = np.zeros((size, size))
    np.add.at(
        matrix, (ids[:, :, None], ids[:, None, :]), volume[:, None, None] * gram / 20
    )
    np.linalg.cholesky(matrix)
    return matrix


def fan(info):
    """Return M1, M2, curl, corner orientation signs and polyhedral volume.

    Radial edges point out from the origin. An internal face points from
    lower to higher home. C maps radial circulation to oriented curl flux,
    with C = balance.loops(info, D) * signs in the stored loop convention.
    """
    faces = np.asarray(info["faces"])
    if faces.shape != (80, 3):
        raise ValueError("expected an L1 survey")
    xyz = chart(faces).xyz
    tri = xyz[faces]
    volume = np.abs(np.linalg.det(tri)) / 6
    if np.any(volume <= 0):
        raise ValueError("degenerate cone")
    edges, _, slots, _ = memory.chart(info)
    a, b = edges.T
    homes = np.arange(len(faces))[:, None]
    owners = (
        np.broadcast_to(homes, slots.shape)
        .ravel()[np.argsort(slots.ravel())]
        .reshape(-1, 2)
    )
    owners.sort(axis=1)
    low, high = owners.T
    D = np.zeros((80, 120), int)
    D[low, np.arange(120)] = 1
    D[high, np.arange(120)] = -1
    # For [0,a,b] Stokes gives radial a minus radial b. Reverse it if
    # its normal points away from the higher-numbered home.
    normal = np.cross(xyz[a], xyz[b])
    offsets = np.einsum("ec,ekc->ek", normal, tri.mean(axis=1)[owners])
    if np.any(offsets[:, 0] * offsets[:, 1] >= 0):
        raise ValueError("same-side tetrahedra")
    orient = np.sign(offsets[:, 1]).astype(int)
    C = np.zeros((120, 42), int)
    C[np.arange(120), a] = orient
    C[np.arange(120), b] = -orient
    np.testing.assert_array_equal(D @ C, 0)

    # For each tetrahedron tabulate affine vector fields at its four
    # vertices. Whitney field i is λ_0 grad λ_i - λ_i grad λ_0.
    grad = np.linalg.inv(tri).transpose(0, 2, 1)
    apex = -grad.sum(axis=1)
    whitney = np.zeros((80, 4, 3, 3))
    whitney[:, 0] = grad
    idx = np.arange(3)
    whitney[:, 1 + idx, idx] = -apex[:, None, :]

    # The side opposite vertex i is the next boundary edge in cyclic order.
    # The field (x - v_i)/(3 V) has outward flux one there and zero elsewhere.
    side = np.roll(slots, -1, axis=1)
    vertices = np.pad(tri, ((0, 0), (1, 0), (0, 0)))
    rt = vertices[:, :, None, :] - tri[:, None, :, :]
    rt *= D[homes, side][:, None, :, None] / (3 * volume[:, None, None, None])
    local = C[side[:, :, None], faces[:, None, :]]
    curls = 2 * np.cross(apex[:, None, :], grad)
    reconstructed = np.einsum("tei,tkec->tkic", local, rt)
    np.testing.assert_allclose(
        reconstructed, np.broadcast_to(curls[:, None], rt.shape), atol=1e-12, rtol=0
    )

    # Only here compare the geometric operator to the delivered convention.
    np.testing.assert_array_equal(D, balance.design(info)[0])
    stored = balance.loops(info, D)
    signs = np.sign((C * stored).sum(0)).astype(int)
    np.testing.assert_array_equal(C, stored * signs)
    return (
        mass(whitney, volume, faces, 42),
        mass(rt, volume, side, 120),
        C,
        signs,
        float(volume.sum()),
    )
