"""Identify the neighbour, the delay and the action on the three corner slots."""

from dataclasses import dataclass
import numpy as np
from flint import nmod_mat

from .late import LAGS

P = 241
W = 15
J = (W - W**2) % P


def inv(x):
    return pow(int(x), -1, P)


def features(data):
    if data.shape[1:] != (3, 2, 22) or data.dtype != np.uint8 or np.any(data >= P):
        raise ValueError("Require two complete corner differences per lane")
    x = data.reshape(-1, 2, 22).astype(np.int64)
    u = x.reshape(-1, 3, 2, 22).sum(axis=1).repeat(3, axis=0) % P
    local = (
        np.stack(
            [
                -x[:, :, 5:17],
                u[:, :, 5:17],
                x[:, :, 3:15],
                u[:, :, 3:15],
                x[:, :, 4:16],
            ],
            axis=2,
        )
        % P
    )
    return x, local


def project(row):
    # Four combinations of nine comparisons annihilate all five local inputs.
    m, _ = nmod_mat(row[:, :9].tolist(), P).nullspace()
    return [[int(m[i, j]) for i in range(9)] for j in range(4)]


def det(a, b, c):
    return (
        (a[0] * b[1] - a[1] * b[0]) * c[2]
        + (a[1] * b[2] - a[2] * b[1]) * c[0]
        + (a[2] * b[0] - a[0] * b[2]) * c[1]
    ) % P


def possible(x, local):
    # A true reply and its two shifts are dependent after projection.
    rows = np.array([project(r) for r in local[:, 0]], dtype=np.int64)
    z = x.reshape(-1, 22).T
    for lag in LAGS:
        j = 3 + lag
        for start in range(0, len(x), 32):
            block = rows[start : start + 32]
            a, b, c = [
                ((block @ z[k : k + 9]) % P).transpose(1, 0, 2)
                for k in (j, j + 1, j + 2)
            ]
            i, l = np.nonzero(det(a, b, c) == 0)
            last = [v[:, i, l] for v in (a, b, c)]
            keep = np.ones(len(i), dtype=bool)
            for pick in ([0, 1, 3], [0, 2, 3], [1, 2, 3]):
                keep &= det(*(v[pick] for v in last)) == 0
            for sender, k in zip(
                (start + i[keep]).tolist(), l[keep].tolist(), strict=True
            ):
                if sender // 3 != k // 6:
                    yield sender, k // 2, k % 2, lag


def coefficients(f, r, lag):
    z = r[3 + lag : 17 + lag]
    columns = np.vstack([f, z[:-2], z[1:-1], z[2:]])
    m, rank = nmod_mat(columns.T.tolist(), P).rref()
    if rank == 8:
        return None
    if rank < 7 or not m[6, 6]:
        if any(m[i, 7] and all(not m[i, j] for j in range(7)) for i in range(rank)):
            return None
        return ()
    return tuple(int(m[i, 7]) for i in range(7))


def unpack(row):
    a, b, e, p, f, c, d = row
    if not a * b * p:
        return None
    h = b * inv(2 * a) % P
    k = p * inv(b) % P
    if any(
        v % P
        for v in (c - (1 - 6 * h) * k, e - a * c, f - a * d, d * d + 12 * h * h * k)
    ):
        return None
    return a, h, k, d * inv(2 * h * J) % P


def joint(known, f, r, lag):
    # There are only three possible relative phases of the two transmissions.
    if unpack(known) is None:
        return None
    a, b, e, p, _, c, d = known
    z = r[3 + lag : 17 + lag]
    columns = np.vstack([f, z[:-2], z[1:-1]])
    valid = []
    for ratio in (1, W, W**2):
        test = (
            np.array(
                [a * ratio, b * ratio, e * ratio, p * ratio, -a * ratio * d, c, -d]
            )
            % P
        )
        if not np.any((test @ columns - z[2:]) % P):
            valid.append(tuple(map(int, test)))
    if len(valid) > 1:
        raise ValueError("Several compatible slot shifts")
    return valid[0] if valid else None


def fit(x, local, candidate, repairs=None):
    i, j, flip, lag = candidate
    rows = [coefficients(local[i, t], x[j, t ^ flip], lag) for t in (0, 1)]
    if None in rows:
        return None
    if () in rows:
        if repairs is None or rows.count(()) == 2:
            raise ValueError("Rank loss in a consistent comparison")
        t = rows.index(())
        rows[t] = joint(rows[1 - t], local[i, t], x[j, t ^ flip], lag)
        if rows[t] is None:
            return None
        repairs.append(candidate)
    if all(r[4] == r[6] == 0 for r in rows):
        raise ValueError("An alternative fit omits both intervening terms")
    left, right = map(unpack, rows)
    if left is None or right is None:
        return None
    plus, h, k, turn = left
    minus, h2, k2, opposite = right
    if h != h2 or k != k2 or (turn + opposite) % P:
        return None
    # Slot t at the sender reaches slot eta*t+shift at the receiver.
    eta = 1 - 2 * flip
    for shift in range(3):
        factor = pow(W, eta * shift, P)
        a = minus * factor % P
        if plus == a * factor % P:
            return j, lag, a, h, k, turn, eta, shift
    return None


@dataclass
class Connection:
    mate: np.ndarray
    lag: np.ndarray
    a: np.ndarray
    h: np.ndarray
    square: int
    turn: np.ndarray
    eta: np.ndarray
    shift: np.ndarray
    starts: np.ndarray

    def slots(self):
        return (self.eta[:, None] * np.arange(3) + self.shift[:, None]) % 3

    def forecast(self, data, straight=False, omit=False):
        width = int(self.starts.max())
        if width > 19:
            raise ValueError("No common triple")
        state = np.concatenate(
            [v[:, :, 19 - o : 22 - o] for v, o in zip(data, self.starts, strict=True)]
        ).astype(np.int64)
        old, mid, now = state.transpose(2, 0, 1)
        channels = np.arange(2)
        swap = channels ^ ((1 - self.eta[:, None]) // 2)
        phases = np.array([pow(W, int(r), P) for r in self.eta * self.shift])
        if straight:
            phases[:] = 1
            swap = np.broadcast_to(channels, swap.shape)
        a = self.a[:, None] * np.stack((phases, phases**2), axis=1) % P
        h = self.h[:, None]
        c = self.square * (1 - 6 * h) % P
        d = 2 * h * self.turn[:, None] * J * np.array([1, -1]) % P
        if omit:
            d[:] = 0

        def total(v):
            return v.reshape(-1, 3, 2).sum(axis=1).repeat(3, axis=0) % P

        out = []
        for _ in range(8 + width):
            z0 = mid[self.mate[:, None], swap]
            z1 = now[self.mate[:, None], swap]
            reply = (
                a * (2 * h * total(now) - now)
                + c * (z0 + a * old)
                + 2 * a * h * self.square * total(old)
                + d * (z1 + a * mid)
            ) % P
            new = np.empty_like(now)
            new[self.mate[:, None], swap] = reply
            old, mid, now = mid, now, new
            out.append(new)
        return np.stack(out[-8:])


def recover(data, repairs=None):
    x, local = features(data)
    opts = [[] for _ in x]
    for key in possible(x, local):
        result = fit(x, local, key, repairs)
        if result is not None:
            opts[key[0]].append(result)
    if any(len(r) != 1 for r in opts):
        raise ValueError(
            f"No unique slot comparison: {np.bincount([len(r) for r in opts])}"
        )
    mate, lag, a, h, k, turn, eta, shift = np.array([r[0] for r in opts]).T
    square = int(k[0])
    if not np.all(k == square) or np.any((a * a[mate] + square) % P):
        raise ValueError("Incompatible gains")
    if np.any(mate[mate] != np.arange(len(x))) or np.any(lag + lag[mate] != 2):
        raise ValueError("Nonreciprocal reports")
    if np.any(eta != eta[mate]) or np.any((shift[mate] + eta * shift) % 3):
        raise ValueError("Nonreciprocal slot maps")
    for v in (turn, h):
        if np.any(v.reshape(-1, 3) != v[::3, None]):
            raise ValueError("Local response varies across contacts")
    offsets = {0: 0}
    todo = [0]
    while todo:
        i = todo.pop()
        for d in range(3 * i, 3 * i + 3):
            j = mate[d] // 3
            origin = offsets[i] + 1 - lag[d]
            if j in offsets:
                if offsets[j] != origin:
                    raise ValueError("Incompatible origins")
            else:
                offsets[j] = origin
                todo.append(j)
    if len(offsets) != len(data):
        raise ValueError("Disconnected comparison")
    start = min(offsets.values())
    return Connection(
        mate,
        lag,
        a,
        h,
        square,
        turn,
        eta,
        shift,
        np.array([offsets[i] - start for i in range(len(data))]),
    )
