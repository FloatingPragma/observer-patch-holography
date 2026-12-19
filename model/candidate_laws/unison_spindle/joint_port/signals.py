"""One turn between a known preparation and the next sign. No outcomes in design."""
import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader
from .. import clock
from ..return_clock import predict, routes
from ..return_clock.apparatus import STRENGTH

DTYPE = [('label', int), ('start', int), ('end', int), ('charge', int),
         ('jumps', int), ('eta', float), ('z', float), ('port', int),
         ('tail', complex, (5,)), ('plus', bool)]


def design(info, tape, *, frames=None):
    mesh = reader.layout(info)
    word = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int).transpose(1, 0, 2)
    mask = (word//27 != word//3 % 3).any(axis=-1)
    station = np.asarray(info['ballots']) % 2 == 0
    side = np.empty(mesh.n, int)
    first = np.empty(mesh.n, int)
    for k in range(2):
        ids = np.flatnonzero(mesh.slot[:, k] == 0)
        first[mesh.pair[ids, k]] = ids
        side[mesh.pair[ids, k]] = 1-2*k

    replay = reader.replay(info, tape, mask, stop=routes.PREFIX, report=True)
    ready = np.ones(mesh.n, bool)
    rows = []
    for t, link in enumerate(replay['U']):
        z = (tape['lo'][t]-tape['hi'][t])/np.sqrt(12)
        u = reader.pulses(ports.H[mesh.port], z)
        src, jumps, tied, full, _ = routes.trace(mesh, word[t], u, link)
        if frames is not None:
            edges = first[src]
            head = np.where(side[src, None, None] > 0, u[edges], reader.adjoint(u[edges]))
            frames.append((src, full @ reader.adjoint(head), mesh.port[edges], z[edges]*side[src]))
        end = np.flatnonzero(mask[t] & ready[src])
        start = src[end]
        after = word[t, end, -1]//3 % 3-1
        if np.any((after != 0) & (after != word[t, start, 0]//27-1)):
            raise ValueError('inconsistent route')
        row = np.zeros(len(end), DTYPE)
        row['label'], row['start'], row['end'] = t+1, start, end
        row['charge'] = np.where(tied[end], 0, after)
        row['jumps'] = jumps[end]
        row['eta'] = np.where(station[end], 1., STRENGTH)
        row['port'] = mesh.port[first[start]]
        row['z'] = z[first[start]]*side[start]
        first_turn = reader.pulses(ports.H[row['port']], row['z'])
        rest = full[end] @ reader.adjoint(first_turn)
        view = predict.AXES[end % 2]
        row['tail'] = (view.conj()[:, None] @ rest)[:, 0]
        rows.append(row)
        ready = station & mask[t]
    return np.concatenate(rows)


def open_signs(info, tape, signs, *, frames=None):
    d = design(info, tape, frames=frames)
    observed = signs[d['label']-1, d['end']]
    if not np.all(abs(observed) == 1):
        raise ValueError('silent endpoint')
    d['plus'] = observed > 0
    return d


def chance(d, amplitude):
    p = (1-d['eta'])/2+d['eta']*abs(amplitude)**2
    if not np.all(np.isfinite(p)) or np.any(p > 1+1.e-9):
        raise ArithmeticError('unstable station forecast')
    return p.clip(0, 1)


def ordered(d):
    """Coefficients of a separate clock turn followed by the port."""
    pulse = reader.pulses(ports.H[d['port']], d['z'])
    bra = (d['tail'][:, None] @ pulse)[:, 0]
    return tuple(bra @ (p @ reader.RESET) for p in (predict.FIXED, predict.LOW, predict.HIGH))


class Joint:
    """Exact reduction of the clock and a rank-one triplet port to two levels."""

    def __init__(self, d):
        self.z = d['z']*(d['port'] != 1)
        n = ports.N[1]
        alpha, beta = 2/5, np.sqrt(6)/5
        v = (ports.P[d['port'], :3, :3] @ n-alpha*n)/beta
        v[d['port'] == 1] = 0
        ready, bra = reader.RESET[:3], d['tail'][:, :3]
        a, b = bra @ n, (bra*v).sum(axis=1)
        u, w = n @ ready, v.conj() @ ready
        self.total = a*u+b*w
        self.diagonal = a*u-b*w
        self.cross = a*w+b*u
        self.rest = bra @ ready-self.total
        fixed, low, self.high = ordered(d)
        # On port 1 the clock and the pulse commute.
        aligned = d['port'] == 1
        self.rest[aligned] = low[aligned]
        np.testing.assert_allclose(fixed[aligned], self.total[aligned], atol=1.e-12, rtol=0.)

    def parts(self, inv):
        """Remove the two fast phases. inv=0 gives the limiting coefficients."""
        t = self.z*inv
        gap = np.hypot(1-t/5, 2*np.sqrt(6)*t/5)
        shift = self.z*(t-2/5)/(1+gap)
        diff = ((1-t/5)*self.diagonal+(2*np.sqrt(6)/5)*t*self.cross)/gap
        a = (self.total+diff)*np.exp(.5j*(self.z+shift))/2
        b = (self.total-diff)*np.exp(.5j*(self.z-shift))/2+self.rest
        return a, b, self.high

    def amplitude(self, x):
        """Stable on the small-angle interval, including zero and coincident levels."""
        delta = x-self.z/5
        mix = (2*np.sqrt(6)/5)*self.z
        gap = np.hypot(delta, mix)
        phase = np.exp(.5j*(self.z-x))
        value = self.total*np.cos(gap/2)
        value += (.5j*np.sinc(gap/(2*np.pi)))*(delta*self.diagonal+mix*self.cross)
        return phase*value+self.rest*np.exp(-1j*x)+self.high*np.exp(-1j*clock.RHO*x)
