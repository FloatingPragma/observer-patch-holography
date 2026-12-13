"""Two source-selected sweep lines on the ten occupied holders."""

from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags, eye, hstack, kron

from . import protected_split as p
from .joint_rates import replay
from ..transfer.calendar import schedule

LAYERS = ((6, 2), (7, 1, 5), (4, 8, 0), (3,))
UNIT = 10**9
G = p.G
INDICES = (916, 1179)


def wiring(mounted=False):
    route = p.e.m.route(10, mounted)
    assert route["layers"] == list(map(list, LAYERS))
    raw = Path(p.e.__file__).with_suffix(".json").read_bytes()
    old = json.loads(raw)
    assert old["holders"][2:] == route["holders"]
    assert old["priorities"][2:] == route["priorities"]
    assert old["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    return dict(**route, manifest=old["manifest"], path_sha256=sha256(raw).hexdigest())


class Guide:
    def __init__(self):
        self.data = p.e.m.sector(10)[0]
        w, stride, codes, cuts = self.data
        self.d = cuts[:, :-1] ** 2 / 108
        self.y = np.repeat(self.d.sum(1), 5)
        self.eye = eye(len(self.y), format="csr")
        self.signs, self.det = p.e.projection()
        self.gates = []
        for k in range(9):
            ix = codes.searchsorted(
                codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
            )
            rank = (w[:, :k] == 1).sum(1)
            swap = kron(eye(len(w), format="csr")[ix], eye(5), format="csr")
            both = (w[:, k] == 1) & (w[:, k + 1] == 1)
            for j, s in enumerate(self.signs):
                swap += kron(
                    diags(((rank == j) & both).astype(float)),
                    s - np.eye(5),
                    format="csr",
                )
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
        return (
            diags(np.repeat(h * np.cos(t * omega) - y * z, 5))
            + diags(np.repeat(y * G, 5)) @ s
        )

    def layer(self, links, t=1):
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
        """Undo calendar prefix and electric realignment, without forming W."""
        a, b, prefix = schedule(LAYERS, 9)
        for layer in prefix[::-1]:
            for k in layer:
                d = np.repeat(self.d[:, k], 5)
                x = drift((0.5 - b[k]) * d) @ (
                    self.gate(k).conj().T @ (drift((b[k] - 3.5) * d) @ x)
                )
        return drift(np.repeat(self.d @ (b - a), 5)) @ x

    def basis(self):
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

    def prepare(self):
        cols = []
        for j, a, y in self.basis():
            x = self.undo(a @ y[:, j])
            assert abs(x[0]) > 0.001
            cols.append(x * np.exp(-1j * np.angle(x[0])))
        return np.column_stack(cols)


def drift(x):
    return diags(np.exp(-1j * x))


@lru_cache(maxsize=1)
def source():
    """Native motion.sector(10) data and the two orthonormal columns."""
    guide = Guide()
    v = guide.prepare()
    v.setflags(write=False)
    return guide.data, v


def signed_seed():
    """The last signed P launch, with every holder occupied."""
    ids = p.e.m.sector(10)[2]
    seed = np.zeros((1260, 5))
    seed[ids[0, 1, 2], 0] = np.array([(-1) ** sum(a) for a in p.e.m.LAYOUTS]) / np.sqrt(
        27
    )
    return seed.ravel()


def probes():
    return np.column_stack((np.eye(2), np.array([[1, 1], [1, 1j]]) / np.sqrt(2)))


def meter(a):
    x = probes()
    rates = np.diag(x.conj().T @ a @ x).real
    assert np.min(rates) > -1e-12 and np.max(rates) < 1 + 1e-12
    return np.rint(UNIT * rates).astype(int).tolist()


def read(mounted=False):
    chart = wiring(mounted)
    g = Guide()
    data, v = source()
    w = data[0]
    sites = np.where(w == 1)[1].reshape(-1, 6)
    adjacent = (sites[:, 1::2] - sites[:, ::2] == 1).all(1)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    assert np.linalg.norm(even @ g.det) < 1e-12
    assert abs(np.trace(even) - 1) < 1e-12
    seed = signed_seed()
    h = g.generator(LAYERS[0])
    x = v.copy()
    tags = []
    price = 0
    for layer in LAYERS:
        y = x.reshape(-1, 5, 2)
        t = even @ y
        a = t[adjacent].reshape(-1, 2)
        t = t.reshape(-1, 2)
        split = np.einsum("a,iak->ik", g.det, y)
        tags.append(
            dict(
                even=meter(t.conj().T @ t),
                adjacent=meter(a.conj().T @ a),
                split=meter(split.conj().T @ split),
            )
        )
        price = price + x.conj().T @ (g.generator(layer) @ x)
        x = g.layer(layer) @ x
    z = np.diag(v.conj().T @ x)
    assert np.linalg.norm(x - v * z) < 1e-10
    return dict(
        **chart,
        unit=UNIT,
        indices=list(INDICES),
        seed=np.rint(UNIT * abs(seed @ v) ** 2).astype(int).tolist(),
        tags=tags,
        duration=meter(price / 32),
        start=meter(v.conj().T @ (h @ v) / 32),
        end=meter(x.conj().T @ (h @ x) / 32),
        return_ports=np.rint(UNIT * (1 + np.stack((z.real, z.imag), axis=1)) / 2)
        .astype(int)
        .tolist(),
    )


verify = replay("seed", "tags", "duration", "start", "end", "return_ports")


if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
