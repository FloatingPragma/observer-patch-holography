"""A single detached stock, a touching pair and the actual price at G."""

import json
from pathlib import Path

from flint import ctx
import numpy as np
from scipy import sparse

from . import lower_escape as le

OUT = Path(__file__).with_suffix(".json")
LAGS = 245
# Slope of the electric sum in LCC, CLC and CCL order.
SLOPES = np.array([[-27, 11, 9], [5, -21, 9], [5, 3, -15]])


def active(d):
    # G block on 45,46 when a single positive at 45 has price offset d.
    g = 27 * np.pi
    return d + 2.5 + g + np.array([-1, 1]) * np.hypot(g, 2.5)


def layouts(shift):
    """Success support for either price, with a lower bound for its absolute change."""
    left, right = {}, {}
    x, y = np.triu_indices(446, k=100)
    x += 4
    y += 4
    for order, s in enumerate(SLOPES):
        for side in (0, 1):
            if order == side * 2:
                continue  # L detached, included separately
            r = np.stack([x, y, y + 1] if side == 0 else [x - 1, x, y], axis=1)
            r = r[(r[:, 0] >= 4) & (r[:, -1] <= 449)]
            d = (r - 221) @ s - (4 - 7 * shift)
            touched = ((r == 45) | (r == 46)).any(axis=1)
            assert not np.any(
                touched
                & (abs(d) <= 215)
                & ~((side == 0) & (r[:, 0] >= 45) & (r[:, 0] <= 46))
            )
            for v, d0 in zip(r[np.abs(d) <= 3], d[np.abs(d) <= 3], strict=True):
                if side == 0:
                    left[tuple(v) + (int(order == 1),)] = abs(d0)
                else:
                    right[(v[2], v[0], v[1], int(order == 0))] = abs(d0)
            if side == 0:
                for _, a, b in r[touched & (abs(d) <= 215)]:
                    d0 = (np.array([45, a, b]) - 221) @ s - (4 - 7 * shift)
                    distance = min(abs(active(d0)))
                    assert abs(distance - 3) > 0.01
                    if distance <= 3:
                        assert (
                            shift == 1
                            and d0 in (-4, -172)
                            and a >= 146
                            and distance > 0.15
                        )
                        for f in (45, 46):
                            left[(f, a, b, int(order == 1))] = 0.15
    return left, right


def pair_panel(left, right, slots, entry):
    x, y = left + np.array(np.triu_indices(right - left + 1, 1))
    K = len(x)
    x = np.tile(x, 2)
    y = np.tile(y, 2)
    z = np.arange(2 * K) < K  # L comes first
    slopes = entry**2 - (entry + np.where(z, -3, 1)) ** 2
    price = slopes * (x - y) + (entry**2 - (entry - 2) ** 2) * (y - 221)
    phase = le.checked_phase(price)
    ops = []
    for t in range(7):
        U = sparse.diags(phase, format="csr")
        for i in range(3):
            touch = (y == x + 1) & (slots[x] == t)
            if i == 0:
                a = np.flatnonzero(touch & z)
                b = a + K
            elif i == 1:
                a = np.flatnonzero((slots[x] == t) & ~touch)
                b = a + right - x[a] - 1
            else:
                a = np.flatnonzero((slots[y] == t) & (y < right))
                b = a + 1
            mat = le.r.flight.rotations(price[b] - price[a])
            A, B, C, D = mat
            M = sparse.csr_matrix(
                (
                    np.hstack([A - 1, B, C, D - 1]),
                    (np.hstack([a, a, b, b]), np.hstack([a, b, a, b])),
                ),
                shape=U.shape,
            )
            U = U + U @ M
        edge = ((x == left) & (slots[left - 1] == t)) | (
            (y == right) & (slots[right] == t)
        )
        ops.append((U, edge))
    return np.column_stack([x, y, z]), ops


def separate(data, slots, rightward):
    xyz = data[:, 0]
    receivers = data[:, 1:]
    lo, hi = (292, 396) if rightward else (88, 205)
    n = LAGS
    # receivers tuple for each (x,y,isLC)
    sites, ops = pair_panel(lo, hi, slots, -3 if rightward else -2)
    pos, ix = np.unique(receivers, axis=0, return_inverse=True)
    ids = np.array([np.flatnonzero((sites == a).all(axis=1))[0] for a in pos])
    ix = ix.ravel()
    z = np.arange(hi + 1, 450) if rightward else np.arange(4, lo)
    assert np.all((z[0] <= xyz) & (xyz <= z[-1])) and len(data) <= 115
    starts = np.unique(xyz)
    zi = starts - z[0]
    iz = xyz - z[0]
    change = 9 if rightward else 5
    ph = le.checked_phase(change * (z - 221))
    assert len(ops) == 7 and max(np.max(np.diff(op.indptr)) for op, _ in ops) <= 4
    a, b, c, d = le.r.flight.rotations(change)

    def evolve(reverse):
        state = np.zeros((len(sites), len(ids)), complex)
        state[ids, np.arange(len(ids))] = 1
        s = np.eye(len(z), dtype=complex)[:, zi]
        moments = []
        errs = []
        for j in range(n * 7):
            t = (-j - 1 if reverse else j) % 7
            U, edge = ops[t]
            err = np.linalg.norm(state[edge]) ** 2 if edge.any() else 0
            if t == slots[hi if rightward else lo - 1]:
                err += np.linalg.norm(s[0 if rightward else -1]) ** 2
            errs.append(np.sqrt(err))
            idx = np.flatnonzero(slots[z[:-1]] == t)
            sl, sr = s[idx], s[idx + 1]
            s[idx], s[idx + 1] = a * sl + b * sr, c * sl + d * sr
            s *= ph[:, None]
            state = U @ state
            if j % 7 == 6:
                moments.append(
                    state[ids[ix]][:, ix] * s[iz][:, np.searchsorted(starts, xyz)]
                )
        return np.array(moments), np.array(errs)

    M, f = evolve(False)
    _, back = evolve(True)
    return M, f, back


def terminals(slots):
    left, right = zip(layouts(0), layouts(1), strict=True)
    panels = []
    exposed = []
    for j, records in enumerate((left, right)):
        keys = sorted(set(records[0]) | set(records[1]))
        block, f, b = separate(np.array(keys), slots, j)
        exposed.append((f, b))
        panels.append((records, keys, block))
    lower, f, b = le.split(slots, LAGS)
    exposed.append((np.linalg.norm(f, axis=1), np.linalg.norm(b, axis=1)))
    fw, bw = np.max(exposed, axis=0)
    # Allow 4e-7 on each multi-column boundary norm including le's padding.
    errors = le.errors(fw[:, None] + 3e-7, bw[:, None] + 3e-7, LAGS)

    for case in range(4):
        sign, shift = divmod(case, 2)
        parts = []
        costs = []
        for records, keys, block in panels:
            js = [keys.index(k) for k in records[shift]]
            parts.append(block[:, js][:, :, js])
            costs.extend(records[shift].values())
        # L beyond CC with the positives touching. Its only layout is
        # (4,5,105) or (5,6,106), both with cost +3.
        j = 2 * shift
        parts.append(lower[:, sign, j : j + 1, j : j + 1])
        costs.append(3)
        mat = np.zeros((LAGS, len(costs), len(costs)), complex)
        lo = 0
        for part in parts:
            hi = lo + part.shape[1]
            mat[:, lo:hi, lo:hi] = part
            lo = hi
        yield mat, np.array(costs), errors


def herm(G, w):
    m = len(w)
    weights = np.array([np.trace(w, offset=-j) for j in range(m)]) / m
    x = np.einsum("i,ijk->jk", weights[1:], G)
    return np.eye(len(G[0])) * weights[0].real + x + x.conj().T, weights


def certify(G, dy, X, dx, weights, goal):
    """Minimize a bound by updating an auxiliary mixture. Check every proposal."""
    m = len(dx)
    a = le.gram(X)[:, :, 0, 0]
    reg = np.eye(m) * 1e-5
    J = le.sqrtm(a + reg)
    H = np.linalg.inv(J)
    amp = np.sqrt(weights)
    rho = np.diag(weights**3 / sum(weights**3))
    best = 1
    for i in range(35):
        b = le.gram(np.einsum("ijk,kj->i", G, rho))[:, :, 0, 0]
        p = H @ le.sqrtm(J @ (b + reg) @ J) @ H
        v, z = np.linalg.eigh(p)
        w = np.clip(v, 0.01, 100)
        C = (z * w) @ z.conj().T
        D = (z / w) @ z.conj().T
        assert m < 350 and np.linalg.norm(z) < 20 and len(G[0]) <= 62
        assert np.linalg.norm(z @ z.conj().T - np.eye(m)) < 1e-10
        A, j = herm(X[:, None, None], C)
        B, k = herm(G, D)
        B = B * amp[:, None] * amp
        val, Q = np.linalg.eigh(B)
        check = (val[-1] + 1e-6) * np.eye(len(B)) - B
        chol = np.linalg.cholesky(check)
        assert (
            np.linalg.norm(chol) < 100
            and np.linalg.norm(check - chol @ chol.conj().T) < 1e-9
        )
        ax = A[0, 0].real + 2 * np.abs(j) @ dx + 0.0001
        by = val[-1] + 2 * np.abs(k) @ dy + 0.0001
        score = (np.sqrt(ax * by) + 1e-6) ** 2
        best = min(score, best)
        if best < goal:
            break
        u = amp * Q[:, -1]
        rho = rho + (np.outer(u, u.conj()) / np.vdot(u, u) - rho) * (2 / (i + 3))
    return float(best)


def read():
    _, slots, manifest = le.r.fg.launch.work_order.chart()
    assert np.flatnonzero(slots == 6).tolist() == [45]
    results = []
    with ctx.workdps(50):
        X, f, b = le.close(slots, LAGS)
        for i, (G, costs, dy) in enumerate(terminals(slots)):
            dx = le.errors(f[:, [i]], b[:, [i]], LAGS)
            weights = [np.ones(len(costs)), 1 - costs / 3]
            ceilings = [
                certify(G, dy, X[:, i], dx, w, goal)
                for w, goal in zip(weights, (0.946, 0.889), strict=True)
            ]
            results.append(
                dict(
                    launch=le.r.SITES[i % 2],
                    symmetry=1 - 2 * (i // 2),
                    layouts=len(costs),
                    near_price_upper=0.947,
                    weighted_upper=0.89,
                )
            )
            assert ceilings[0] < 0.947 and ceilings[1] < 0.89
    return dict(manifest=manifest, lags=LAGS, results=results)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
