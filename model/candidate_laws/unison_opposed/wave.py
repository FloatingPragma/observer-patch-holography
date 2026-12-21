"""What can two homes infer from the opposed triplets?"""

from .law import width
from ..unison_tally.meters import OPEN, OTHER, FROM_ZERO, require
from ..chime import sphere, memory
from ..unison import versions
from ..unison_loom.connection import H, S
import numpy as np
from .clocks import split, front

E = 0.5001e-6
Z = np.sqrt(2) * E


def align(info, lab, w):
    rows, n, cols = lab.shape
    require(cols == 4 + n + w, "width")
    near = np.array(info["neighbors"])
    here = np.arange(n)
    rev = np.array(
        [[info["neighbors"][j].index(i) for j in v] for i, v in enumerate(near)]
    )

    def once(k):
        a = lab[:, :, k]
        require(((a > 0).sum(axis=0) == 1).all(), "return")
        return a.max(axis=0).astype(np.int64)

    op = once(OPEN)
    gain = once(OTHER) - op
    require(min(gain) > 0, "gain")
    receipts = lab[:, :, 4 : 4 + n]
    require(np.all((receipts > 0).sum(axis=0) <= 1), "duplicate echo")
    echo = receipts.max(axis=0)
    require(
        (echo[here[:, None], near] == op[:, None] + 2 * gain[:, None]).all(),
        "near echo",
    )
    star = np.r_[0, near[0]]
    ref = lab[:, :, FROM_ZERO].max(axis=0)
    require(np.array_equal(ref[star], op[star] + gain[star] * [0, 1, 1, 1]), "origin")
    dist = None
    if np.all(echo > 0):
        dist, missing = np.divmod(echo - op[:, None], 2 * gain[:, None])
        require(not missing.any() and (dist == dist.T).all(), "reciprocity")
        require(
            np.array_equal(dist == 0, np.eye(n, dtype=bool)) and (dist >= 0).all(),
            "self range",
        )
        require(np.array_equal(ref - op, dist[0] * gain), "network")
        require(((dist == 1).sum(axis=0) == 3).all(), "all adjacent")
    stamp = lab[:, :, -w]
    require(np.all((stamp == 0).sum(axis=0) == 1) and np.all(stamp >= 0), "one opening")
    where = stamp.argsort(axis=0)[1:]
    require(
        np.all(stamp[where, here] == op + gain * np.arange(rows - 1)[:, None]), "stamp"
    )
    return near, rev, where, dist


def order(info, lab, w):
    near, rev, where, dist = align(info, lab, w)
    rows, n, _ = lab.shape
    here = np.arange(n)
    data = lab[where, here, -w + 1 :] * 1.0e-6
    q = data[:, :, 0]
    a, b = np.split(data[:, :, 1:], 2, axis=-1)
    word = a + 1j * b
    before, after = word[:, :, :3], word[:, :, 3:6]
    require(
        (before[1:] == after[:-1]).all()
        and (after[:, near, rev] == after.conj()).all(),
        "phase",
    )
    f = word[:, :, 6:].reshape(rows - 1, n, 2, -1, 3)
    require(
        np.max(abs(abs(before) - 1)) <= Z and np.max(abs(abs(after) - 1)) <= Z,
        "link norm",
    )
    ports = abs(f[:, :, :, 0])
    discrepancy = abs((ports**2).sum((2, 3)) / 3 - q)
    require(
        np.all(discrepancy <= E + Z * (2 * ports + Z).sum((2, 3)) / 3 + 1.0e-10),
        "reported power",
    )
    return near, rev, where, dist, q, before, after, f


C = 2 * np.ones((3, 3)) / 3 - np.eye(3)


def regions(a, c, d, tol, windows):
    # Intersect with |a b^2 - 2 c b + d| <= tol where a >= 0.
    if a == 0:
        require(c == 0 and abs(d) <= tol, "silent")
        return windows
    disc = c * c - a * (d - tol)
    require(disc >= 0, "empty")
    r = np.sqrt(disc)
    lo, hi = (c - r) / a, (c + r) / a
    dark = c * c - a * (d + tol)
    pieces = [(lo, hi)]
    if dark > 0:
        j = np.sqrt(dark)
        pieces = [(lo, (c - j) / a), ((c + j) / a, hi)]
    return [
        (max(x, i), min(y, j))
        for x, y in windows
        for i, j in pieces
        if max(x, i) <= min(y, j)
    ]


def local(out, r, l, near, rev, prev, post, b):
    # All terms in these comparisons use the star of home 0 only.
    i, j = near[0], rev[0]
    p, q = prev[1:-1, 0], post[1:-1, 0]
    x, y = r[1:-1, 0], l[1:-1, 0]
    d, e = 0.5j * (r[2:, 0] - r[:-2, 0]), 0.5j * (l[2:, 0] - l[:-2, 0])

    def shifted(vec, z):
        return vec[1:-1, i, j] * z

    f = 0.5j * (shifted(r @ C, q) - shifted(r, p) @ C)
    g = 0.5j * (shifted(l, q) @ C - shifted(l @ C, p))

    def sq(a, z):
        return (abs(a) ** 2 + abs(z) ** 2).sum(1)

    n, m, t = sq(x, y), sq(f, g), sq(d, e)
    c = (d * y.conj() + e * x.conj()).real.sum(1)
    star = np.sqrt((abs(r[1:-1, i]) ** 2 + abs(l[1:-1, i]) ** 2).sum((1, 2)))
    ep = Z * (np.sqrt(18) + star)
    et = 2 * Z * np.sqrt(6)
    err = ep * (2 * np.sqrt(m) + ep) + et * (2 * (np.sqrt(t) + np.sqrt(n)) + et) + 1e-10
    windows = [(-1.0, 1.0)]
    for k in range(len(n)):
        windows = regions(n[k] + m[k], c[k], t[k] - m[k], err[k], windows)
        require(any(a <= b <= z for a, z in windows), "local interval")
    out.update(
        star=[[float(x), float(y)] for x, y in windows],
        star_frames=len(n),
        naive=int((abs(t - b * b * n - (1 - b * b) * m) > err).sum()),
        nogap=int((abs(t - m) > err).sum()),
    )


def estimate(r, l, near, rev, out, b):
    # A single pair, rightward to 0 from one neighbour.
    ii, jj = near[0], rev[0]
    u = (r @ C)[:-1, ii, jj]
    v = l[:-1, 0, :]
    x = r[1:, 0, :]
    y = (l @ C)[1:, ii, jj]
    total = abs(u) ** 2 + abs(v) ** 2
    cross = -(v.conj() * x + u.conj() * y).imag
    err = 2 * Z
    inp = np.sqrt(total)
    last = np.sqrt(abs(x) ** 2 + abs(y) ** 2)
    tol = err * (inp + last + err) + err * (2 * inp + err) + 1e-10
    require((abs(cross - b * total) <= tol).all(), "local signed calibration")
    ids = np.argwhere(total > 0.01)
    if not len(ids):
        return
    t, k = ids[0]
    h = cross[t, k] / total[t, k]
    dh = tol[t, k] / total[t, k]
    out.update(pair=[int(ii[k]), 0], stamp=int(t), local=[float(h - dh), float(h + dh)])
    return t, h, dh


def bound(x, e):
    return e * (2 * x + e) + 1e-10


def size(*x):
    return np.sqrt(sum((abs(a) ** 2).sum((1, 2)) for a in x))


def energy(r, l, near, rev, before, after, b, out, cal):
    n = len(near)
    x, y = r[1:-1], l[1:-1]
    d, e = 0.5j * (r[2:] - r[:-2]), 0.5j * (l[2:] - l[:-2])
    s = size(x, y)
    mag = size(d, e)

    def impulse(prev, now):
        def trans(a, m):
            return a[:, near, rev] * m

        return 0.5j * (trans(x @ C, now) - trans(x, prev) @ C), 0.5j * (
            trans(y, now) @ C - trans(y @ C, prev)
        )

    f, g = impulse(before[1:-1], after[1:-1])
    mom = size(f, g)
    B = s**2 - mom**2
    D = mag**2 - mom**2
    err = Z * np.sqrt(6 * n)
    dN = bound(s, err)
    dD = bound(mag, err)
    dP = bound(mom, err + Z * s)
    require(np.all(abs(D - b * b * B) <= dD + dN + dP), "mass shell")
    signed = ((x.conj() * e + y.conj() * d).sum((1, 2))).real
    ds = err * (s + mag + err) + dN + 1e-10
    require(np.all(abs(signed - b * s**2) <= ds), "signed shell")
    a = np.sqrt(max(0, 1 - b * b))
    require(
        np.all(
            size(d - b * y - a * f, e - b * x - a * g)
            <= err * (2 + a) + a * Z * s + 1e-9
        ),
        "local identity",
    )
    # Estimate only from powers rather than from the signed action.
    keep = B > dP + dN
    if keep.any():
        w = (dD + dN + dP)[keep] / B[keep]
        q = D[keep] / B[keep]
        out.update(squared=[float((q - w).max()), float((q + w).min())])
    if cal:
        t, h, dh = cal
        later = np.arange(len(B)) > t + 1
        limit = dD + dN + dP + abs(B) * dh * (2 * abs(h) + dh)
        require(np.all(abs(D - h * h * B)[later] <= limit[later]), "future")
        out["held"] = int(later.sum())
    old = size(*impulse(after[1:-1], after[1:-1]))
    other = old**2 * (1 - b * b) + s * s * b * b
    fail = abs(other - mag**2) > bound(old, err + Z * s) + dN + dD
    out.update(
        frames=len(s),
        resolved=int(keep.sum()),
        zero=int((abs(D) > dD + dP).sum()),
        frozen=int(fail.sum()),
    )
    # The mixed term generally survives a restriction to one home.
    point = (
        abs(d) ** 2
        + abs(e) ** 2
        - (1 - b * b) * (abs(f) ** 2 + abs(g) ** 2)
        - b * b * (abs(x) ** 2 + abs(y) ** 2)
    ).sum(2)
    out["largest_local"] = float(np.max(abs(point)))


def read(info, tape, name, arm, mono=False):
    lab = tape["lab"]
    rows, n, _ = lab.shape
    out = dict(rows=rows)
    if rows < 4:
        return out, {}
    near, rev, where, dist, q, before, after, modes = order(
        info, lab, width("live", arm)
    )
    here = np.arange(n)
    initial = np.asarray(info["initial_loads"], int)
    r, l = modes[:, :, 0, 0], modes[:, :, 1, 0]
    theta = versions.THETA if name == "spindle" else 0
    b = np.sin(theta)
    out["complete"] = dist is not None
    cal = estimate(r, l, near, rev, out, b)
    # Forecast both triplets, including the comparison on the other side.
    real = after[:-1] if arm != "free" else np.ones_like(after[:-1])
    right = np.cos(theta) * ((r[:-1] @ C)[:, near, rev] * real) - 1j * b * l[:-1]
    left = np.cos(theta) * (l[:-1, near, rev] * real) @ C - 1j * b * r[:-1]
    take = here if dist is not None else np.array([0])
    er = Z * (1 + np.sqrt(3) * (1 + Z) + abs((r[:-1] @ C)[:, near, rev]) + 1)
    el = Z * (
        1
        + np.sqrt(3) * (1 + Z + np.max(abs(l[:-1, near, rev]), axis=-1, keepdims=True))
        + 1
    )
    require((abs(right - r[1:])[:, take] <= er[:, take]).all(), "right")
    require((abs(left - l[1:])[:, take] <= el[:, take]).all(), "left")
    out["forecast"] = int(2 * right[:, take].size)
    codes = sphere._codes(info).reshape(n, rows, 3).transpose(1, 0, 2).astype(int)
    stock = codes[where, here, -1] // 3 % 3 - initial
    launch = (here == 0).astype(float) if mono else initial - 1
    power = q - launch**2
    expect = stock + power if arm == "linked" else stock
    ratio = (after * before.conj()).prod(2)
    require(
        np.max(abs(ratio[:, take] - np.exp(-1j * H * expect[:, take])))
        <= (1 + Z) ** 6 - 1 + H * E + 1e-10,
        "field",
    )
    if arm == "free":
        before = after = np.ones_like(before)
    local(out, r, l, near, rev, before, after, b)
    if dist is None:
        return out, {}
    if mono:
        out.update(front(q, dist, np.cos(theta), near))
    energy(r, l, near, rev, before, after, b, out, cal)
    slots = memory.chart(info)[2]
    i, k = np.where(here[:, None] < near)
    j = near[i, k]
    require((where[:, i] == where[:, j]).all(), "correspondence")
    close = tape["close"][where[:, i], slots[i, k]]
    delta = power[:, i] - power[:, j]
    value = (delta * close).sum() - (power * stock).sum()
    norm = (power * power).sum()
    sigma = np.sqrt((delta * delta).sum() / S)
    if norm > 0:
        out.update(beta=float(value / norm), sem=float(sigma / norm))
    vacant = launch == 0
    out.update(vacant=int(vacant.sum()), reached=int((q[:, vacant].max(0) > E).sum()))
    if arm == "free":
        out.update(split(modes, dist, launch, theta))
    return out, dict(charge=q, stock=stock)
