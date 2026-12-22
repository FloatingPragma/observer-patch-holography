"""Prediction from blind fringes, then opening the power and control banks."""

import numpy as np
from ..unison_tally.meters import require
from ..unison_loom.connection import S
from ..chime import sphere, memory
from ..unison import versions
from .wave import order, align

E = 0.5001e-6
Z = np.sqrt(2) * E
C = 2 * np.ones((3, 3)) / 3 - np.eye(3)


def err(v, d):
    return d * (2 * np.abs(v) + d) + 1.0e-11


def mag(z):
    return np.sqrt((abs(z) ** 2).sum(-1))


def blind(A, B, n, b):
    # No contact powers passed to this reader.
    R = np.stack([-(A + B).imag, (A + B).real, n * (A - B).imag], axis=-1)
    clock = mag(R)
    dc = 2 * np.sqrt(3) * E
    if b > 0.01:
        total = R[..., 0] / b
        limit = 2 * E / b
        shift = total**2 - clock**2
        d = err(total, limit) + err(clock, dc)
        return R, (total, limit, shift, d)
    return R, None


def powers(U, V, X, Y):
    """Bounds on the absolute turn and speed using just four powers."""
    for readout in (U, V, X, Y):
        require(np.all(readout >= 0), "negative power")

    def angle(x, y):
        lo = np.arctan2(np.sqrt(np.maximum(0, y - E)), np.sqrt(x + E))
        hi = np.arctan2(np.sqrt(y + E), np.sqrt(np.maximum(0, x - E)))
        return lo, hi

    a1, a2 = angle(U, V)
    b1, b2 = angle(X, Y)
    low = max(0.0, float(np.max(a1 - b2)), float(np.max(b1 - a2)))
    high = min(np.pi / 2, float(np.min(a2 + b2)), float(np.min(np.pi - a1 - b1)))
    require(low <= high + 1.0e-10, "common turn")
    # One observed fast transfer gives a lower bound on the supremum.
    speed = np.maximum(0, abs(X - V) - 2 * E) / (U + V + 2 * E)
    return [low, high], float(speed.max())


def compare_contact(data, u0, v0, n, b):
    A, B, U, V, X, Y = data
    response, pred = blind(A, B, n, b)
    turn, speed = powers(U, V, X, Y)
    require(
        turn[0] - 1.0e-10 <= np.arcsin(b) <= turn[1] + 1.0e-10 and speed <= n + 1.0e-10,
        "power reading",
    )
    # J is the advance of the centroid in units of unnormalized power.
    # Rows are clock readings. Columns identify links, last axis orients.
    N = U + V
    J = X - V
    require(np.max(abs(J - U + Y)) <= 4 * E + 1e-11, "two power banks")
    T = mag(response)
    dt = 2 * np.sqrt(3) * E
    D = err(T, dt) + err(N, 2 * E) + err(J, 2 * E)
    require(np.all(abs(N * N - J * J - T * T) <= D), "individual interval")
    o = dict(
        turn=turn,
        speed=speed,
        all=int(J.size),
        active=int((N > 2 * E).sum()),
        moving=int((abs(J) > 2 * E).sum()),
    )
    if pred is not None:
        norm, dn, squared, ds = pred
        require(np.max(abs(norm - N)) <= dn + 2 * E + 1e-11, "blind power")
        require(np.all(abs(squared - J**2) <= ds + err(J, 2 * E)), "blind motion")
        band = mag(response[..., 1:]) / n
        db = 2 * np.sqrt(2) * E / n
        fail = abs(N * N - J * J - band**2) > err(N, 2 * E) + err(J, 2 * E) + err(
            band, db
        )
        bias = abs(N * N - J * J - response[..., 0] ** 2) > err(N, 2 * E) + err(
            J, 2 * E
        ) + err(response[..., 0], 2 * E)
        o.update(
            blind=int((squared > ds).sum()),
            mid=int(fail.sum()),
            one=int(bias.sum()),
            negative=int(((squared < 0) & (squared + ds >= 0)).sum()),
        )
    # Both orientations are now expressed in the same frame.
    T2 = mag(response.sum(axis=2))
    N2 = N.sum(2)
    J2 = J.sum(2)
    missing = N2**2 - J2**2 - T2**2
    tol = err(N2, 4 * E) + err(J2, 4 * E) + err(T2, 2 * dt)
    require(np.all(missing >= -tol), "mixed sign")
    # Independent reading from the previous ordinary triplets. z cancels.
    delta = u0[:, :, 0] * v0[:, :, 1] - u0[:, :, 1] * v0[:, :, 0]
    du = np.sqrt(3) * Z
    de = du * (abs(u0).sum(2) + abs(v0).sum(2) + 2 * du)
    require(
        np.all(
            abs(missing - 4 * n * n * abs(delta) ** 2)
            <= tol + 4 * n * n * err(delta, de)
        ),
        "mixed determinant",
    )
    o.update(
        seams=int(missing.size),
        mixed=int((missing > tol).sum()),
        certified=int((abs(delta) > de).sum()),
    )
    return o


def witness(info, tape, name, arm):
    lab = tape["lab"]
    rows, m, _ = lab.shape
    r = dict(rows=int(rows))
    if rows < 4:
        return r, {}
    _, _, where, _, q, _, _, modes = order(info, lab, 26)
    return r, dict(
        where=where, modes=modes, close=tape["close"], clock=lab[:, :, : 4 + m], q=q
    )


def stack(x, y):
    return np.stack([x, y], axis=-1)


def analyze(info, tape, name, arm, ref):
    lab = tape["lab"]
    rows, m, _ = lab.shape
    result = dict(rows=int(rows))
    if rows < 4:
        return result, {}
    here = np.arange(m)
    where = ref["where"]
    require(np.array_equal(ref["close"], tape["close"]), "passive")
    require(np.array_equal(ref["clock"], lab[:, :, : 4 + m]), "echo control")

    # Check the adjacent calibration without consulting the other instrument.
    near, rev, positions, dist = align(info, lab, 25)
    require(np.array_equal(where, positions), "same marks")
    z = lab[where[1:], here, -24:].reshape(rows - 2, m, 8, 3) * 1.0e-6
    ar, ai, br, bi, u, v, x, y = z.transpose(2, 0, 1, 3)
    a = ar + 1j * ai
    h = br + 1j * bi
    modes = ref["modes"]
    # Reconstruct the two individual local input and output comparisons
    # from the ordinary monitor, without using the balanced detector.
    r = modes[:, :, 0, 0]
    l = modes[:, :, 1, 0]
    before = r[:-1] @ C
    after = l[1:] @ C
    for p, w, e in [
        (before, u, np.sqrt(3) * Z),
        (l[:-1], v, Z),
        (r[1:], x, Z),
        (after, y, np.sqrt(3) * Z),
    ]:
        require((abs(abs(p) ** 2 - w) <= err(p, e) + E).all(), "independent power")
    for p, q, w, e in [(before, after, h, np.sqrt(3) * Z), (l[:-1], r[1:], a, Z)]:
        require(
            (abs(p.conj() * q - w) <= e * (abs(p) + abs(q) + e) + Z + 1e-11).all(),
            "independent fringe",
        )
    b = np.sin(versions.THETA if name == "spindle" else 0)
    n = np.sqrt(1 - b * b)

    def score(i, k):
        j = near[i, k]
        t = rev[i, k]
        A = stack(a[:, j, t], h[:, j, t])
        B = stack(h[:, i, k], a[:, i, k])
        U = stack(u[:, i, k], v[:, i, k])
        V = stack(v[:, j, t], u[:, j, t])
        X = stack(x[:, j, t], y[:, j, t])
        Y = stack(y[:, i, k], x[:, i, k])
        u0 = stack(before[:, i, k], l[:-1, i, k])
        v0 = stack(l[:-1, j, t], before[:, j, t])
        return compare_contact((A, B, U, V, X, Y), u0, v0, n, b)

    result["near"] = score(np.array([0]), np.array([0]))
    result["peer"] = int(near[0, 0])
    if dist is None:
        return result, {}
    i, k = np.where(here[:, None] < near)
    j = near[i, k]
    result["joint"] = score(i, k)
    # Power predicted at each home from changes to the centroid. No open
    # contribution from angular mixing, since C preserves total power.
    q = ref["q"]
    current = (x + y - u - v).sum(2) / 3
    require((abs(q[1:] - q[:-1] - current) <= 6 * E + 1e-10).all(), "continuity")
    codes = sphere._codes(info).reshape(m, rows, 3).transpose(1, 0, 2).astype(int)
    initial = np.asarray(info["initial_loads"], int)
    require((where[:, i] == where[:, j]).all(), "correspondence")
    stock = codes[where, here, -1] // 3 % 3 - initial
    power = q - (initial - 1) ** 2 if arm == "opening" else q - (here == 0)
    slots = memory.chart(info)[2]
    close = tape["close"][where[:, i], slots[i, k]]
    delta = power[:, i] - power[:, j]
    value = (delta * close).sum() - (power * stock).sum()
    norm = (power * power).sum()
    sigma = np.sqrt((delta * delta).sum() / S)
    if norm > 0:
        result.update(gain=float(value / norm), noise=float(sigma / norm))
    return result, {}
