"""Three moving reports on a finite open guide, including arbitrarily late stops."""

from itertools import permutations, product

import numpy as np
from mpmath import mp
from mpmath.ctx_iv import MPIntervalContext

from ...dynamics import _layers
from . import polarized, walls as w

N, OFFSET, COUNT = 48, 147, 10
X, Y, Z = w.path.indices(N)
APERTURES = (4, 6, 8, 10)
START = 16
STOPS = (0, 40, 100, 200, 400)


def reflect(h):
    return 1 + 1j - h


def labels(t, d, e):
    return -0.5 - d + 1j * t, 0.5 + 1j * (t - e), 1.5 + d + 1j * t


def equations(t, d, e):
    a, b, c = labels(t, d, e)
    u = w.incoming(reflect(c), a) * w.incoming(reflect(c), b)
    rhs = (2 + d + 1j * e) * w.cell(c) ** N / (w.incoming(a, c) * u)
    r = d + 1j * e - rhs
    p = (w.cell(a) * w.cell(b) * w.cell(c)) ** (N // 2) / (
        u * w.incoming(reflect(b), a)
    )
    return p.imag, r.real, r.imag


def roots(j, iv):
    """The guesses locate boxes. Only opposite interval signs certify existence."""
    m = mp.clone()
    m.dps = 130

    def phase(t):
        return N * (m.atan(t / 1.5) + m.atan((t - 1) / 1.5)) - 2 * (
            m.atan(2 * t - 1) + m.atan(t - 0.5)
        )

    start = m.findroot(lambda t: phase(t) - m.pi * j, (0.5, 0.8))
    root = m.findroot(equations, (start, 0, 0))
    widths = ("1e-78", "1e-83", "1e-83")
    box = []
    for x, y in zip(root, widths, strict=True):
        t, r = iv.mpf(str(x)), iv.mpf(y)
        box.append(iv.mpf([(t - r).a, (t + r).b]))
    for k, axis in enumerate(box):
        lo, hi = box.copy(), box.copy()
        lo[k], hi[k] = axis.a, axis.b
        assert equations(*lo)[k] * equations(*hi)[k] < 0
    return labels(*box)


def rounded(v):
    b = complex(float(v.real.mid), float(v.imag.mid))
    assert 1e-110 < abs(b) < 1e110 and abs(v - b) < abs(b) * 1e-15
    return b


def factor(h, k):
    return (h - k - 1) * (reflect(h) - k - 1) / ((h - k) * (reflect(h) - k))


def wave(j, iv):
    abc = roots(j, iv)
    phase = iv.mpc(1)
    slots = []
    for h in abc:
        phase *= ((h - 1) / h) ** 2 / w.cell(h)
        for r in (h, reflect(h)):
            z = w.cell(r)
            odd = (r - 1 - 1j) / r
            slots.append(
                (
                    r,
                    np.array(
                        [
                            rounded(z ** (x // 2) * (odd if x % 2 else 1))
                            for x in range(N)
                        ]
                    ),
                )
            )
    assert abs(abs(phase) - 1) < 1e-60
    # Keep both the reflected labels and their coordinate tables alive.
    psi = np.zeros(len(X), complex)
    for bits in product(range(2), repeat=3):
        args = [slots[2 * i + b] for i, b in enumerate(bits)]
        amp = iv.mpc(1)
        for bit, h in zip(bits, abc, strict=True):
            if bit:
                amp *= w.left(h)
        for (a, x), (b, y), (c, z) in permutations(args):
            u = rounded(amp * factor(a, b) * factor(a, c) * factor(b, c))
            vals = u * x[X] * y[Y] * z[Z]
            assert abs(vals).max() < 100
            psi += vals
    norm = np.linalg.norm(psi)
    assert norm > 10
    return psi / norm, rounded(phase)


def exchanges():
    for i in range(N - 1):
        q = np.arange(N)
        q[i], q[i + 1] = i + 1, i
        a, b, c = np.sort([q[X], q[Y], q[Z]], axis=0)
        target = a + b * (b - 1) // 2 + c * (c - 1) * (c - 2) // 6
        ix = np.flatnonzero(np.arange(len(target)) < target)
        both = np.flatnonzero(((X == i) & (Y == i + 1)) | ((Y == i) & (Z == i + 1)))
        yield ix, target[ix], both


def turn(p, v, bonds, inverse=False, control=False):
    for k in bonds:
        a, b, d = p[k]
        delta = (0.5 + (-0.5j if inverse else 0.5j)) * (v[b] - v[a])
        v[a] += delta
        v[b] -= delta
        if control:
            v[d, 1] *= -1j


def layout(wire):
    priorities = wire["priorities"][OFFSET : OFFSET + N - 1]
    order = sorted(range(N - 1), key=priorities.__getitem__)
    layers = [
        [order[j] for j in layer] for layer in _layers([(k, k + 1) for k in order])
    ]
    return w.prefix(priorities), layers


def modes(p, pre):
    iv = MPIntervalContext()
    iv.dps = 135
    vec, phase = zip(*(wave(i, iv) for i in range(1, COUNT + 1)), strict=True)
    v = np.column_stack(vec)
    phase = np.array(phase)
    assert np.diff(np.sort(np.angle(phase))).min() > 1e-3
    assert np.linalg.norm(v.conj().T @ v - np.eye(COUNT)) < 1e-11
    for links in reversed(pre):
        turn(p, v, links, inverse=True)
    return v, phase


def launch(v):
    """Maximize weight in the first sixteen seats, then discard the rest at launch."""
    a = v[Z < START]
    _, u = np.linalg.eigh(a.conj().T @ a)
    target = v @ u[:, -1]
    clipped = target.copy()
    clipped[Z >= START] = 0
    clipped /= np.linalg.norm(clipped)
    return clipped, float(np.linalg.norm(target - clipped))


def tails(v, residue):
    rates = {}
    for r in APERTURES:
        tail = v[Z - X > r]
        gram = tail.conj().T @ tail
        upper = float(np.linalg.eigvalsh(gram)[-1]) + 1e-8
        gap = upper * np.eye(COUNT) - gram
        root = np.linalg.cholesky(gap)
        assert np.linalg.norm(gap - root @ root.conj().T) < 1e-13
        rates[str(r)] = dict(
            far_span=upper,
            close=1 - (residue + float(np.sqrt(upper)) + w.PREPARATION + w.ROUND) ** 2,
        )
    return rates


def reports(p, layers, src):
    v = np.column_stack([src, src])
    rows = []
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            prob = abs(v) ** 2
            assert max(abs(prob.sum(axis=0) - 1)) < 1e-11
            close = Z - X <= 6
            rows.append(
                dict(
                    count=len(layers) * n,
                    centre=(((X + Y + Z) / 3) @ prob).tolist(),
                    close=(close @ prob).tolist(),
                    beyond_start_and_close=((close & (X >= START)) @ prob).tolist(),
                    past_25_and_close=((close & (X > 25)) @ prob).tolist(),
                )
            )
        if n < max(STOPS):
            for links in layers:
                turn(p, v, links, control=True)
    return rows


def read(mounted=False):
    wire = w.path.step.wire(mounted)
    pre, layers = layout(wire)
    p = list(exchanges())
    v, phase = modes(p, pre)
    src, residue = launch(v)
    raw = v.copy()
    bounds = []
    for links in layers:
        bounds.append(tails(raw, residue))
        turn(p, raw, links)
    assert np.linalg.norm(raw - v * phase) < 1e-11
    return dict(
        **{
            k: wire[k] for k in ("seed", "manifest_sha256", "archive_sha256", "release")
        },
        holders=wire["holders"][OFFSET : OFFSET + N],
        layers=layers,
        transform_size=sum(map(len, pre)),
        prices=(-np.angle(phase)).tolist(),
        residue=residue,
        preparation_radius=w.PREPARATION,
        roundoff=w.ROUND,
        bounds=bounds,
        reports=reports(p, layers, src),
        balance=polarized.neutralize(wire),
        signs=polarized.detector(3),
    )


if __name__ == "__main__":
    w.cli(read, __file__)
