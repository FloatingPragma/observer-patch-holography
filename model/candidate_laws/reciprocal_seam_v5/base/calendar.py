"""Evolution operators for six colours and two weak pairs on the registered ten-home path.

The nine contacts of the path are served in four disjoint layers, again and again. Every stock
pattern carries five colour components, so the neutral sector has 1260 x 5 = 6300 amplitudes.
"""

from functools import lru_cache
from itertools import combinations, pairwise, permutations, product

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import diags, eye, hstack, kron

from .electric import CHARGE_THIRDS
from .release import PHASE_DENOMINATOR, RATE

G = RATE
UNIT = 10**9
# Contacts k = (k, k + 1) of the path in the order of their priorities.
LAYERS = ((6, 2), (7, 1, 5), (4, 8, 0), (3,))
# Eigenlines of the two reflection sectors with the lowest price.
INDICES = (916, 1179)
KEEP = 4.5
DELAY = np.array([0, 2, 3, 4, 10, 12, 14])
BATCH = 96
CASES = ("CCCLUULCCC", "LCCCULCCCU")


def sector():
    """Patterns of six singles of colour type and two weak pairs, with the charge left of each cut."""
    forms = []
    for u in combinations(range(10), 2):
        for lower in combinations(sorted(set(range(10)) - set(u)), 2):
            forms.append([4 if i in u else 5 if i in lower else 1 for i in range(10)])
    w = np.array(forms, np.int16)
    stride = 6 ** np.arange(9, -1, -1, dtype=np.int64)
    codes = w @ stride
    order = codes.argsort()
    w, codes = w[order], codes[order]
    cuts = np.cumsum(np.asarray(CHARGE_THIRDS)[w], axis=1)
    assert np.all(np.diff(codes) > 0) and np.all(cuts[:, -1] == 0)
    return w, stride, codes, cuts


def colour():
    """Adjacent exchanges of six colours on the five-dimensional span of neutral words."""
    labels = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    # Antisymmetric pairs on (0, 1), (2, 3) and (4, 5), joined by the colour determinant.
    odd = {}
    for missing in permutations((1, 2, 3)):
        sign = (-1) ** sum(a > b for a, b in combinations(missing, 2))
        for flips in product((False, True), repeat=3):
            letters = []
            for omitted, flip in zip(missing, flips, strict=True):
                pair = [c for c in (1, 2, 3) if c != omitted]
                letters += pair[::-1] if flip else pair
            odd[tuple(letters)] = sign * (-1) ** sum(flips)
    assert len(odd) == 48
    basis = [np.array([odd.get(t, 0) for t in labels]) / np.sqrt(48)]
    moves = [
        [labels.index(t[:k] + t[k : k + 2][::-1] + t[k + 2 :]) for t in labels] for k in range(5)
    ]
    for b in basis:
        for s in moves:
            y = b[s]
            for r in basis:
                y -= r * (y @ r)
            if np.linalg.norm(y) > 1e-11:
                basis.append(y / np.linalg.norm(y))
    z = np.column_stack(basis)
    np.testing.assert_allclose(z.T @ z, np.eye(5), rtol=0, atol=2e-14)
    swaps = [z.T @ z[s] for s in moves]
    for s, m in zip(moves, swaps, strict=True):
        np.testing.assert_allclose(z[s], z @ m, rtol=0, atol=2e-14)
    return swaps


def projection():
    """The five exchanges and the tensor with one determinant on each triple of ranks."""
    # The determinant on each side is the simultaneous -1 space
    # for the four adjacent transpositions within the two triples.
    swaps = colour()
    h = sum(np.eye(5) + swaps[i] for i in (0, 1, 3, 4))
    a, b = np.linalg.eigh(h)
    assert abs(a[0]) < 1e-13 and a[1] > 1
    assert abs(b[0, 0] ** 2 - 1 / 3) < 1e-13
    # Fix the relative phase against the declared launch tensor.
    return swaps, -np.sign(b[0, 0]) * b[:, 0]


def align(priority):
    """Sort the prefix by visit height, with contact 0 even."""
    heights = [0]
    for a, b in pairwise(priority):
        assert a != b
        heights.append(heights[-1] + (1 if b > a else -1))
    stop = max(heights)
    layers = [
        [j for j, h in enumerate(heights) if h <= level and (level - h) % 2 == 0]
        for level in range(min(heights), stop)
    ]
    return layers, stop % 2


def schedule(layers, n):
    """Return the centres of the visits, their targets and the height prefix."""
    if sorted(k for layer in layers for k in layer) != list(range(n)):
        raise ValueError("Each bond must be active once per sweep")
    a = np.empty(n)
    for t, layer in enumerate(layers):
        for k in layer:
            a[k] = t + 0.5
    if not n or any(np.diff(a) == 0):
        raise ValueError("Require a path and disjoint contacts in each matching")
    prefix, start = align(a)
    if start == 1:
        prefix.append(list(range(1, n, 2)))
    return a, (1 + 2 * (np.arange(n) % 2)) * (len(layers) / 4), prefix


def drift(x):
    return diags(np.exp(-1j * x))


class Guide:
    """Sparse exchange gates and electric prices on the neutral sector of the path."""

    def __init__(self):
        self.data = sector()
        w, stride, codes, cuts = self.data
        self.d = cuts[:, :-1] ** 2 / PHASE_DENOMINATOR
        self.y = np.repeat(self.d.sum(1), 5)
        self.eye = eye(len(self.y), format="csr")
        self.signs, self.det = projection()
        self.gates = []
        for k in range(9):
            ix = codes.searchsorted(codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1]))
            rank = (w[:, :k] == 1).sum(1)
            swap = kron(eye(len(w), format="csr")[ix], eye(5), format="csr")
            both = (w[:, k] == 1) & (w[:, k + 1] == 1)
            for j, s in enumerate(self.signs):
                swap += kron(diags(((rank == j) & both).astype(float)), s - np.eye(5), format="csr")
            swap.data[abs(swap.data) < 1e-13] = 0
            swap.eliminate_zeros()
            self.gates.append((swap, ix))

    def gate(self, k, t=1):
        """Local joint turn exp[-it(D_k + g(I-S_k))]."""
        s, ix = self.gates[k]
        d = self.d[:, k]
        m = (d + d[ix]) / 2
        z = d - m
        omega = np.hypot(z, G)
        h = np.exp(-1j * t * (m + G))
        y = 1j * h * np.sin(t * omega) / omega
        return diags(np.repeat(h * np.cos(t * omega) - y * z, 5)) + diags(np.repeat(y * G, 5)) @ s

    def layer(self, links, t=1):
        """One count with the given disjoint contacts open."""
        u = drift(t * (self.y - np.repeat(self.d[:, list(links)].sum(1), 5)))
        for k in links:
            u = self.gate(k, t) @ u
        return u

    def generator(self, links):
        h = diags(self.y)
        for k in links:
            h = h + G * (self.eye - self.gates[k][0])
        return h

    def reflection(self):
        """Orthonormal real bases for reflection minus and plus."""
        w, stride, codes, _ = self.data
        r = np.eye(5)
        for stop in range(5, 0, -1):
            for s in self.signs[:stop]:
                r = s @ r
        a, b = np.linalg.eigh(r)
        assert np.max(abs(abs(a) - 1)) < 1e-13
        ix = codes.searchsorted(w[:, ::-1] @ stride)
        e = eye(len(w), format="csr")
        small = np.flatnonzero(ix > np.arange(len(w)))
        pair = e[:, small]
        rev = e[:, ix[small]]
        fixed = e[:, ix == np.arange(len(w))]
        for sign in (-1, 1):
            yield hstack(
                [
                    kron((pair + rev) / np.sqrt(2), b[:, sign * a > 0]),
                    kron((pair - rev) / np.sqrt(2), b[:, sign * a < 0]),
                    kron(fixed, b[:, sign * a > 0]),
                ],
                format="csr",
            )

    def undo(self, x):
        """Undo calendar prefix and electric realignment, without forming the sweep."""
        a, b, prefix = schedule(LAYERS, 9)
        for layer in prefix[::-1]:
            for k in layer:
                d = np.repeat(self.d[:, k], 5)
                x = drift((0.5 - b[k]) * d) @ (
                    self.gate(k).conj().T @ (drift((b[k] - 3.5) * d) @ x)
                )
        return drift(np.repeat(self.d @ (b - a), 5)) @ x

    def basis(self):
        """Eigenvectors of one aligned sweep in each reflection sector."""
        d = drift(0.5 * self.y)
        r = self.layer(range(0, 9, 2), 0.5) @ d
        m = d @ self.layer(range(1, 9, 2)) @ d
        spectrum = []
        for j, b in zip(INDICES, self.reflection(), strict=True):
            a = r.T @ b
            v = (a.T @ (m @ a)).toarray()
            assert np.max(abs(v - v.T)) < 1e-12
            h = v.real + 0.271 * v.imag
            del v
            q, y = eigh(h, driver="evd")
            spectrum.append(q)
            assert min(q[j] - q[j - 1], q[j + 1] - q[j]) > 0.00034
            assert np.linalg.norm(y.T @ y - np.eye(len(q))) < 1e-8
            assert np.linalg.norm(h @ y - y * q) < 1e-8
            assert np.linalg.norm(h @ y[:, j] - q[j] * y[:, j]) < 1e-11
            yield j, a.conj(), y
        for i, j in enumerate(INDICES):
            cross = abs(spectrum[i][j] - spectrum[1 - i]).min()
            assert cross > 0.000186


@lru_cache(maxsize=1)
def full():
    """All eigenlines of the sweep, with the stationary vectors below the price limit."""
    g = Guide()
    steps = [g.layer(b) for b in LAYERS]
    gens = [g.generator(b) for b in LAYERS]
    prices, phases, residual, flags = [], [], [], []
    for j, a, y in g.basis():
        for first in range(0, y.shape[1], BATCH):
            x = g.undo(a @ y[:, first : first + BATCH])
            assert abs(np.linalg.norm(x, axis=0) - 1).max() < 1e-10
            base = x
            d = np.zeros(x.shape[1])
            for u, h in zip(steps, gens, strict=True):
                d += np.einsum("ij,ij->j", x.conj(), h @ x).real
                x = u @ x
            z = np.einsum("ij,ij->j", base.conj(), x)
            z /= abs(z)
            # The real combination 1 + 0.271 i identifies a projection of each phase.
            # Suppress the mirror solution before checking the residual of the low lines.
            for k in np.flatnonzero(d < KEEP):
                mirror = (1 + 0.271j) / (1 - 0.271j) * z[k].conjugate()
                assert abs(z[k] - mirror) > 0.01
                line = x[:, k] - mirror * base[:, k]
                line /= np.linalg.norm(line)
                base[:, k] = line
                d[k] = 0
                for u, h in zip(steps, gens, strict=True):
                    d[k] += np.vdot(line, h @ line).real
                    line = u @ line
                x[:, k] = line
                dot = np.vdot(base[:, k], line)
                z[k] = dot / abs(dot)
            residual.extend(np.linalg.norm(x - base * z, axis=0))
            phases.extend(z)
            prices.extend(d)
            for k in range(len(z)):
                if d[k] < KEEP:
                    line = base[:, k].copy() * np.exp(-1j * np.angle(base[0, k]))
                    flags.append((d[k], j, first + k, line))
    prices = np.array(prices)
    residual = np.array(residual)
    phases = np.array(phases)
    ids = np.argsort(np.angle(phases))
    adjacent = abs(phases[ids] - phases[np.roll(ids, 1)])
    near = np.empty(len(ids))
    near[ids] = np.minimum(adjacent, np.roll(adjacent, -1))
    keys = sorted(flags, key=lambda x: x[0])
    x = np.column_stack([v for _, _, _, v in keys])
    frames = [x]
    for u in steps[:-1]:
        frames.append(u @ frames[-1])
    return np.stack(frames), [(j, k) for _, j, k, _ in keys], prices, residual, near


def four():
    """The four lines with the lowest price, at each of the four stops of a sweep."""
    return full()[0][:, :, :4]


def delays(z):
    """Weights on seven paired delays that cancel every beat between the four lines."""
    gaps = np.array([np.angle(a / b) for a, b in combinations(z, 2)])
    m = np.cos(np.outer(np.r_[0, gaps], DELAY - 14.5))
    weights = np.linalg.solve(m, np.eye(7)[0])
    assert np.linalg.svd(m, compute_uv=False)[-1] > 0.01
    assert min(weights) > 0.025 and np.linalg.norm(m @ weights - np.eye(7)[0]) < 1e-12
    witness = np.array([0.9871, 0.0114, 0.3975, -0.2787, -0.0938, -1.0])
    assert min(np.cos(np.outer(np.arange(15), gaps)) @ witness) > 0.0234
    return weights


def read():
    """Prices, determinant weights, phases and delays of the lowest stationary lines."""
    v, keys, p, e, gap = full()
    order = np.argsort(p)
    low = order[:8]
    assert len(p) == 6300 and len(keys) == 8
    rho = e + 1.1e-10
    assert min(gap) > 1.6e-7 and max(rho / gap) < 0.005
    assert max(e[low]) < 1e-11
    assert min(gap[low]) > 9e-5
    assert min((p - 65 * rho / gap - 1e-8)[order[8:]]) > 4.55
    g = Guide()
    leak = []
    for x in v:
        t = np.einsum("i,kij->kj", g.det, x.reshape(-1, 5, 8))
        leak.append((abs(t) ** 2).sum(0))
    x = v[0, :, :4]
    z = np.diag(x.conj().T @ (g.layer(LAYERS[-1]) @ v[-1, :, :4]))
    weights = delays(z)
    return dict(
        sector=len(p),
        lines=[[int(j == INDICES[1]), k] for j, k in keys],
        unit=UNIT,
        duration=np.rint(p[low] * UNIT).astype(int).tolist(),
        determinant=np.rint(UNIT * np.array(leak)).astype(int).tolist(),
        phases=np.rint(-np.angle(z) * UNIT).astype(int).tolist(),
        paired_delays=DELAY.tolist(),
        weights=np.rint(weights * UNIT).astype(int).tolist(),
    )


def verify(actual, expected):
    """Compare with a stored reading. Each rounded integer may differ by one unit."""
    rounded = ("duration", "determinant", "phases", "weights")
    for name, value in actual.items():
        gap = np.max(abs(np.array(value) - np.array(expected[name])))
        if gap > (1 if name in rounded else 0):
            raise ValueError(f"Calendar reading {name} differs from the stored record")


def half(n, start):
    """One side of a divided path: its words, stationary mean price and sweep."""
    words = sorted(set(permutations([1, 1, 1, 5] + [4] * (n - 4))))
    w = np.array(words)
    e = (np.cumsum(np.array(CHARGE_THIRDS)[w], axis=1) ** 2).sum(1) / PHASE_DENOMINATOR
    identity = np.eye(len(w))
    u = identity
    d = 0
    for layer in LAYERS:
        h = np.diag(e)
        for edge in layer:
            b = edge - start
            if 0 <= b < n - 1:
                order = np.arange(n)
                order[[b, b + 1]] = order[[b + 1, b]]
                swap = identity[[words.index(tuple(row)) for row in w[:, order]]]
                swap[(w[:, b] == 1) & (w[:, b + 1] == 1)] *= -1
                h += G * (identity - swap)
        d = d + u.conj().T @ h @ u
        u = expm(-1j * h) @ u
    z, v = np.linalg.eig(u)
    assert (np.abs(z[:, None] - z) + identity).min() > 0.0038
    assert np.linalg.norm(v.conj().T @ v - identity) < 1e-10
    f = (v * np.diag(v.conj().T @ d @ v).real) @ v.conj().T
    assert np.linalg.norm(f @ u - u @ f) < 1e-10
    return words, f, u
