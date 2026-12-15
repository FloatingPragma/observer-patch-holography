"""Terminal cost and all-age L separation on two registered touching launches."""

import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np
from scipy import sparse

from . import revival_gap as r

OUT = Path(__file__).with_suffix(".json")
N = 335
ENDS = ((4, 5, 105), (4, 6, 106), (5, 6, 106))


def checked_phase(price):
    z = np.exp(-1j * price / 108)
    for x in np.unique(price):
        assert (
            abs(acb(0, -arb(int(x)) / 108).exp() - acb(complex(np.exp(-1j * x / 108))))
            < 1e-13
        )
    return z


def cc_panel(last, slots):
    b = last - 3
    x, y = np.triu_indices(b, k=1)
    x += 4
    y += 4
    price = 5 * (x - 221) + 3 * (y - 221)
    phase = checked_phase(price)
    layers = []
    for t in range(7):
        op = sparse.diags(phase, format="csr")
        for j, h in ((0, x), (1, y)):
            active = (slots[h] == t) & (h < last)
            if not j:
                active &= x + 1 < y
            u = np.flatnonzero(active)
            v = u + (1 if j else last - 1 - h[u])
            assert np.all(h[v] == h[u] + 1)
            a, e, f, d = map(r.fg.rounded, r.fg.step(3 if j else 5))
            arr = np.repeat([a - 1, e, f, d - 1], len(u))
            op = op + op @ sparse.csr_matrix(
                (arr, (np.hstack([u, u, v, v]), np.hstack([u, v, u, v]))),
                shape=op.shape,
            )
        odd = (y == x + 1) & (slots[x] == t)
        layers.append((op, odd))
    return x, y, layers


def split(slots, n, panel=64, last=160):
    """CC and L propagate on disjoint panels, retaining boundary exposure."""
    x, y, pair = cc_panel(panel, slots)
    idx = np.flatnonzero((x <= 5) & (y <= 6))
    ids = np.tile(idx, 2)
    init = np.zeros((len(x), len(ids)), complex)
    init[ids, np.arange(6)] = 1
    k = np.arange(panel + 1, last + 1)
    assert list(zip(x[idx], y[idx], strict=True)) == [z[:2] for z in ENDS]
    z0 = np.array(ENDS)[:, 2]
    zidx = z0 - panel - 1
    phase = checked_phase(-15 * (k - 221))
    a, b, c, d = map(r.fg.rounded, r.fg.step(-15))

    def evo(reverse):
        state = init.copy()
        z = np.eye(len(k), dtype=complex)[:, zidx]
        errors = []
        values = []
        for i in range(n * 7):
            t = (-1 - i if reverse else i) % 7
            err = np.zeros(6)
            if t == slots[panel]:
                err += np.linalg.norm(state[y == panel], axis=0) ** 2 + np.tile(
                    abs(z[0]) ** 2, 2
                )
            if t == slots[last]:
                err += np.tile(abs(z[-1]) ** 2, 2)
            errors.append(np.sqrt(err))
            op, odd = pair[t]
            j = np.flatnonzero(slots[panel + 1 : last] == t)
            left, right = z[j], z[j + 1]
            z[j], z[j + 1] = a * left + b * right, c * left + d * right
            z *= phase[:, None]
            state = op @ state
            state[odd, 3:] *= -1j
            if i % 7 == 6:
                values.append(
                    state[idx].reshape(3, 2, 3).transpose(1, 0, 2) * z[zidx][None, :, :]
                )
        return np.array(values), np.array(errors)

    mats, f = evo(False)
    _, b = evo(True)
    return mats, f, b


def close(slots, n):
    """Keep all charge orders in the central panel."""
    pos, q, phase, groups = r.flight.prepare(181, 261, slots)
    checked_phase(q)
    ops = [r.matrix(phase, grp) for grp in groups]
    starts = [np.flatnonzero((pos == s).all(axis=1))[1] for s in r.SITES]
    assert np.array_equal(q[starts], r.PRICE)
    indices = np.tile(starts, 2)
    init = np.zeros((len(pos), 4), complex)
    init[indices, np.arange(4)] = 1

    def evo(reverse):
        state = init.copy()
        fw = []
        values = []
        for i in range(n * 7):
            op, odd, edge = ops[(-1 - i if reverse else i) % 7]
            fw.append(np.linalg.norm(state[edge], axis=0))
            state = op @ state
            state[odd, 2:] *= -1j
            if i % 7 == 6:
                values.append(state[indices, np.arange(4)])
        return np.array(values), np.array(fw)

    v, fw = evo(False)
    _, bw = evo(True)
    return v, fw, bw


def gram(m):
    if m.ndim == 1:
        m = m[:, None, None]
    n = len(m) + 1
    i, j = np.triu_indices(n, 1)
    a = np.zeros((n, n, *m.shape[1:]), complex)
    a[i, j] = m[j - i - 1]
    a[j, i] = m[j - i - 1].conj().transpose(0, 2, 1)
    a[np.arange(n), np.arange(n)] = np.eye(m.shape[1])
    return a


def sqrtm(m):
    v, S = np.linalg.eigh(m)
    return (S * np.sqrt(np.maximum(v, 1e-10))) @ S.conj().T


def errors(f, b, n):
    a = np.array(
        [
            r.exit_error(
                np.linalg.norm(f[: 7 * j], axis=1), np.linalg.norm(b[: 7 * j], axis=1)
            )
            for j in range(1, n + 1)
        ]
    )
    return np.r_[0, a]


def bound(x, y, dx, dy, rho):
    """Use computed Z and weights only as proposals. Certify the two traces."""
    a = gram(x)[:, :, 0, 0]
    Y = gram(y)
    n = len(a)
    b = np.einsum("ijkl,lk->ij", Y, rho)
    L = np.eye(n) * 1e-5
    J = sqrtm(a + L)
    H = np.linalg.inv(J)
    p = H @ sqrtm(J @ (b + L) @ J) @ H
    v, z = np.linalg.eigh(p)
    w = np.clip(v, 0.01, 100)
    c = (z * w) @ z.conj().T
    D = (z / w) @ z.conj().T
    assert n <= 350 and np.linalg.norm(z) < 20
    assert np.linalg.norm(z @ z.conj().T - np.eye(n)) < 1e-10

    def sums(q, m):
        err = sum(2 * abs(q.diagonal(j).sum()) * m[j] for j in range(1, n)) / n
        return err

    A = (a * c.T).sum(axis=0).sum().real / n
    M = (Y * D.T[:, :, None, None]).sum(axis=0).sum(axis=0) / n
    B = M[0, 0].real
    if len(M) == 2:
        B = (B + M[1, 1].real + np.hypot(B - M[1, 1].real, 2 * abs(M[0, 1]))) / 2
    E = sums(c, dx)
    F = sums(D, dy)
    return (np.sqrt((A + E + 0.0001) * (B + F + 0.0001)) + 1e-6) ** 2


def read():
    _, slots, manifest = r.fg.launch.work_order.chart()
    with ctx.workdps(50):
        launch, f, b = close(slots, N)
        dx = [errors(f[:, [j]], b[:, [j]], N) for j in range(4)]
        certs = []
        for offset in range(7):
            y, f, b = split((slots - offset) % 7, N)
            checks = []
            for i in range(4):
                sign, which = divmod(i, 2)
                start = which + 3 * sign
                j = slice(start, start + which + 1)
                k = slice(which, 2 * which + 1)
                dy = errors(f[:, j], b[:, j], N)
                rho = (
                    np.array([[0.47, -0.42], [-0.42, 0.53]])
                    if not sign
                    else np.array([[0.16, -0.12 - 0.06j], [-0.12 + 0.06j, 0.84]])
                )
                score = bound(
                    launch[:, i],
                    y[:, sign, k, k],
                    dx[i],
                    dy,
                    rho if which else np.ones((1, 1)),
                )
                checks.append(float(score))
            certs.append(checks)
        assert np.all(np.array(certs) < [0.19, 0.444, 0.296, 0.492])
        return dict(
            manifest=manifest,
            lags=N,
            layouts=ENDS,
            clock_bounds=np.array(certs).round(6).tolist(),
        )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
