"""One opening to one sign, from the two delivered copies of a settlement."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ...unison_weave.law import TEST
from .. import clock


def first(grid):
    edge = np.full(grid.n, -1)
    for k in (0, 1):
        ids = np.flatnonzero(grid.slot[:, k] == 0)
        edge[grid.pair[ids, k]] = ids
    if np.any(edge < 0):
        raise ValueError('missing opening')
    return edge, np.where(grid.pair[edge, 0] == np.arange(grid.n), 1, -1)


def collect(info, tape, signs, width=48):
    """Propagate each hand's transfer matrix for one report only."""
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(grid.pair, mesh.ends)
    edge, direction = first(grid)
    ports0 = grid.port[edge]
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    reset = np.ones(grid.n, bool)
    rows = []
    for t in range(min(info['passes'], width)):
        delta = (tape['lo'][t]-tape['hi'][t])/np.sqrt(12)
        pulse = reader.pulses(ports.H[grid.port], delta)
        if not t:
            link = pulse.copy()
            field = np.zeros_like(link)
        code = words[grid.pair[:, 0], t, grid.slot[:, 0]]
        gain = code//3 % 3-code//27
        swap = (gain != 0) & ((code//27+code//9 % 3) % 2 == 1)
        # Cancel the first local pulse on the right, before any carry.
        # The reader inserts either the joint or the separated operation here.
        route = np.arange(grid.n)
        chain = pulse[edge].copy()
        low = direction == 1
        chain[low] = reader.adjoint(chain[low])
        for batch in grid.visits:
            a, b = grid.pair[batch].T
            chain[a] = pulse[batch]@chain[a]
            chain[b] = reader.adjoint(pulse[batch])@chain[b]
            moved = batch[swap[batch]]
            i, j = grid.pair[moved].T
            route[i], route[j] = route[j], route[i]
            chain[i], chain[j] = reader.adjoint(link[moved])@chain[j], link[moved]@chain[i]
        block = words[:, t]
        ask = (block//27 != block//3 % 3).any(axis=1)
        if not np.all((signs[:, t] != 0) == ask):
            raise ValueError('different sign triggers')
        dst = np.flatnonzero(ask & reset[route])
        src = route[dst]
        data = np.empty(len(dst), dtype=[('report', int), ('start', int), ('end', int),
                    ('port', int), ('z', float), ('view', complex, 5),
                    ('before', int), ('after', int), ('answer', bool, signs.shape[0])])
        data['report'], data['start'], data['end'] = t, src, dst
        data['port'] = ports0[src]
        data['z'] = direction[src]*delta[edge[src]]
        data['view'] = (np.array(TEST)[dst % 2, None, :].conj()@chain[dst])[:, 0]
        data['before'] = block[src, 0]//27
        data['after'] = block[dst, 2]//3 % 3
        data['answer'] = signs[:, t, dst].T > 0
        rows.append(data)
        reset = ask
        link, field = mesh.step(link, field, gain)
    return np.concatenate(rows)


class Response:
    """Rank-one triplet drive in its two-dimensional mixing plane."""

    def __init__(self, data):
        self.z = z = data['z']
        port = data['port']
        row = data['view']
        axis = ports.N[1]
        r = reader.RESET[:3]
        # n is the invariant axis. v is the component of P n perpendicular
        # to it, normalized. On the other direction of the plane P vanishes.
        self.free = port == 1
        self.coupled = ~self.free
        t = row[:, :3]
        v = (ports.P[port, :3, :3]@axis-.4*axis)/np.sqrt(.24)
        v[self.free] = 0.
        self.a = (t@axis)*(axis@r)
        self.b = np.sum(t*v, axis=1)*(v.conj()@r)
        self.e = (t@axis)*(v.conj()@r)+np.sum(t*v, axis=1)*(axis@r)
        self.other = t@r-self.a-self.b
        hit = np.expm1(1j*z)[:, None]*(ports.P[port, :3, :3]@r)
        self.other[self.free] += np.sum(t*hit, axis=1)[self.free]
        self.high = row[:, 3:]@reader.RESET[3:]+np.expm1(-1j*z)*np.sum(
            row[:, 3:]*(ports.Q[port, 3:, 3:]@reader.RESET[3:]), axis=1)
        drive = reader.pulses(ports.H[port], z)
        self.first = (row[:, None]@drive)[:, 0, :3]
        self.last = drive[:, :3, :3]@r
        self.t = t

    def triplet(self, x):
        z = self.z
        h = x-.2*z
        d = np.hypot(h, np.sqrt(.96)*z)
        mixing = h*(self.a-self.b)+np.sqrt(.96)*z*self.e
        together = np.exp(.5j*(z-x))*((self.a+self.b)*np.cos(d/2)
                                       +.5j*np.sinc(d/(2*np.pi))*mixing)
        return self.other*np.exp(-1j*x)+np.where(self.free, self.a, together)

    def probability(self, x, y):
        return abs(self.triplet(x)+self.high*np.exp(-1j*y))**2

    def components(self, kind):
        if kind == 'split':
            a = self.first@clock.AXIS@reader.RESET[:3]
            b = self.first@reader.RESET[:3]-a
        elif kind == 'after':
            a = np.sum(self.t*(self.last@clock.AXIS), axis=1)
            b = np.sum(self.t*self.last, axis=1)-a
        elif kind == 'fast':
            a = self.a*np.exp(.4j*self.z*self.coupled)
            b = self.b*np.exp(.6j*self.z)+self.other
        else:
            raise ValueError('unknown drive')
        return a, b, self.high
