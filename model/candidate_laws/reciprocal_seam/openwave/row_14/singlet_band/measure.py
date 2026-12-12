"""Translate the electrically dressed neutral eight on the closed Level 202 rim."""

# ruff: noqa: E402
# Set single-thread numerical defaults before importing NumPy.
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
import json
import os
from pathlib import Path

for env in [
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
]:
    os.environ[env] = "1"
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from ....electric import CHARGE_THIRDS, swap_term
from ...row_02.charged_recoil_grating import closed_rims as rim
from ...row_13.fragment_threshold.free_fragments import placements
from ..neutral_singlet_profile import measure as compact

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
N = 10
Q = np.array(CHARGE_THIRDS)
X = np.arange(N)
COLOURS = np.array(sorted(set(permutations((1, 1, 2, 2, 3, 3)))))
PITCH = 2 * np.pi / N


def reader(archive=None):
    local = HERE.parents[2] / "runs/level202-r7904/manifest.json"
    assert sha256(local.read_bytes()).hexdigest() == rim.MANIFEST
    saved = json.loads((rim.HERE / "closed-enrollment.json").read_bytes())
    assert saved["manifest_sha256"] == rim.MANIFEST and len(rim.TARGET) == N
    assert [
        a[:2] for a in saved["oriented_gates_owner_peer_slots_rank_receipts_flux"][:10]
    ] == [list(a) for a in rim.loop(rim.TARGET)]
    if archive:
        assert rim.enroll(archive) == saved
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=rim.MANIFEST,
        owners=rim.TARGET,
    )


@lru_cache(None)
def opened():
    return compact.make_registers()


def compression():
    """One 140-dimensional singlet problem per gap winding."""
    q, p, _, _, _, _, il, x = opened()
    gram = (il.T @ il).toarray()
    common = 9 * (il.T @ x @ il).toarray()
    tests = []
    for w in range(4):
        field = ((p + w) ** 2).sum(axis=1) + 3 * w * w
        op = common + (il.T @ diags(field, dtype=int) @ il).toarray()
        count = compact.inertia_below(op, gram, 19, 10)
        assert count == int(w == 0)
        if w == 0:
            assert compact.inertia_below(op, gram, 171, 100) == 1
        tests.append(dict(gap_winding=w, lines_below_18_90=count))
    return tests


@lru_cache(None)
def colour(order):
    B = opened()[5][:90, :5].toarray()
    lookup = {tuple(c): i for i, c in enumerate(COLOURS)}
    moved = np.array([lookup[tuple(c)] for c in COLOURS[:, order]])
    rotated = np.empty_like(B)
    rotated[moved] = B
    U = B.T @ rotated
    assert np.max(abs(rotated - B @ U)) < 1e-13
    U[abs(U) < 1e-13] = 0
    raw = opened()[6][:90, :5].toarray()
    transform = np.rint(np.linalg.pinv(raw) @ raw[np.argsort(moved)]).astype(np.int64)
    assert np.max(abs(transform)) == 1 and np.array_equal(
        raw @ transform, raw[np.argsort(moved)]
    )
    return U, transform


def assemble(rows, cols, blocks, shape):
    """Insert small colour blocks with one column group per source."""
    return coo_matrix(
        (np.concatenate(blocks), (np.concatenate(rows), np.concatenate(cols))),
        shape=shape,
    ).tocsr()


def insert(parts, src, dst, U):
    a, b = np.nonzero(U)
    count = len(src)
    parts[0].append((5 * dst[:, None] + a).ravel())
    parts[1].append((5 * src[:, None] + b).ravel())
    parts[2].append(np.tile(U[a, b], count))


def operator(w, flux, mapping, bond, lookup):
    """One active rotation, or one of ten dressed involutions."""
    y = w[:, mapping]
    f = flux[:, mapping].copy() if bond is None else flux.copy()
    if bond is not None:
        for a, b in set(zip(w[:, bond], y[:, bond])):
            df = swap_term(int(a), int(b), 0).flux
            f[(w[:, bond] == a) & (y[:, bond] == b), bond] += df
    assert np.array_equal(f - np.roll(f, 1, axis=1), Q[y])
    dest = np.array([lookup.get((*a, int(z)), -1) for a, z in zip(y, f[:, -1])])
    order = (np.cumsum(w == 1, axis=1) - 1)[:, mapping][y == 1].reshape(-1, 6)
    groups = defaultdict(list)
    for i, r in enumerate(order):
        if dest[i] >= 0:
            groups[tuple(r)].append(i)
    parts = ([], [], [])
    other = ([], [], [])
    for r, idx in groups.items():
        ortho, integral = colour(r)
        insert(parts, np.array(idx), dest[idx], ortho)
        insert(other, np.array(idx), dest[idx], integral)
    h = assemble(*parts, (5 * len(w),) * 2)
    if bond is not None:
        assert np.max(abs((h - h.T).data), initial=0) < 1e-13
    return h, dest, order, assemble(*other, h.shape)


def build(limit):
    labels = np.array(placements(N, 6, 2, 0))
    assert len(labels) == 1260
    prefix = np.cumsum(Q[labels], axis=1)
    assert np.all(prefix[:, -1] == 0)
    # Only the total winding is cut. A hop changes it by at most four.
    z = prefix.sum(axis=1)
    global_limit = limit + 4
    w0 = -(z // N)
    shift = np.arange(-global_limit // N - 2, global_limit // N + 3)
    offset = w0[:, None] + shift
    a, b = np.nonzero(abs(z[:, None] + N * offset) <= global_limit)
    w = labels[a]
    flux = prefix[a] + offset[a, b, None]
    lookup = {(*y, int(z)): i for i, (y, z) in enumerate(zip(w, flux[:, -1]))}
    assert len(lookup) == len(w)
    loads = (w != 0).astype(int)
    edges = (loads != np.roll(loads, 1, axis=1)).sum(axis=1)
    connected = edges == 2
    assert np.all(connected | (edges == 4))
    values = 8 * edges + (flux * flux).sum(axis=1) / 18 + 5
    H = diags(np.repeat(values, 5), format="csr")
    A = diags(
        np.repeat(144 * edges + (flux * flux).sum(axis=1) + 90, 5),
        format="csr",
        dtype=np.int64,
    )
    T, dest, ordr, L = operator(w, flux, np.roll(X, 1), None, lookup)
    for j in X:
        order = X.copy()
        order[j], order[(j + 1) % N] = order[(j + 1) % N], order[j]
        hop, moved, _, integer = operator(w, flux, order, j, lookup)
        assert np.all((moved >= 0) | (abs(flux.sum(axis=1)) > limit))
        H = H - hop / 2
        A = A - 9 * integer
    assert np.max(abs((T @ H - H @ T).data), initial=0) < 1e-11
    start = np.argmax((w != 0) & (np.roll(w, 1, axis=1) == 0), axis=1)
    return w, flux, connected, start, H, T, dest, ordr, A, L


def orbits(data, limit):
    w, flux, _, _, _, _, dest, order, _, _ = data
    status = np.abs(flux.sum(axis=1)) <= limit
    groups = []
    for i in range(len(w)):
        if not status[i]:
            continue
        sites = []
        matrices = [np.eye(5)]
        while status[i]:
            sites.append(i)
            status[i] = False
            matrices.append(colour(tuple(order[i]))[0] @ matrices[-1])
            i = dest[i]
        assert len(sites) in (5, 10) and i == sites[0]
        if len(sites) == 5:
            s, v = np.linalg.eigh(matrices[-1])
            assert np.max(abs(abs(s) - 1)) < 1e-11
        else:
            assert np.max(abs(matrices[-1] - np.eye(5))) < 1e-11
            s, v = np.ones(5), np.eye(5)
        groups.append((sites, matrices[:-1], s, v))
    return groups


def sector(data, groups, m):
    """Lift one character of actual simultaneous translation of words and seams."""
    parts = ([], [], [])
    base = 0
    phase = np.exp(1j * PITCH * m)
    for sites, matrices, s, v in groups:
        size = len(sites)
        local = v[:, abs(s - phase**size) < 1e-9]
        for shift, (idx, M) in enumerate(zip(sites, matrices)):
            block = (M @ local) * (phase**shift / np.sqrt(size))
            i, j = np.nonzero(abs(block) > 1e-13)
            parts[0].append(5 * idx + i)
            parts[1].append(base + j)
            parts[2].append(block[i, j])
        base += local.shape[1]
    U = assemble(*parts, (data[4].shape[0], base))
    assert np.max(abs((data[5] @ U - U / phase).data), initial=0) < 1e-11
    gram = U.conj().T @ U
    assert np.max(abs(gram.diagonal() - 1)) < 1e-11
    gram.setdiag(0)
    assert np.max(abs(gram.data), initial=0) < 1e-11
    return U


def line(data, orbs, m):
    H = data[4]
    U = sector(data, orbs, m)
    J = U.conj().T @ (H @ U)
    eigen, v = eigsh(J, k=1, which="SA", v0=np.ones(U.shape[1]), tol=1e-13, ncv=30)
    psi = U @ v[:, 0]
    e = eigen[0]
    assert abs(np.linalg.norm(psi) - 1) < 1e-10
    r = np.linalg.norm(H @ psi - e * psi)
    assert e < 18.71
    return psi, float(e), float(r)
