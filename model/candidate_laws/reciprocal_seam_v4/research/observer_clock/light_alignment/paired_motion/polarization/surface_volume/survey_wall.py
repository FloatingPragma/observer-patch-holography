"""Apply the two tag comparison to the irregular registered apertures."""

import json

import numpy as np
from scipy.fft import dct

from ... import survey
from .. import motion, transport
from ..fixed_fork import fork, spatial
from ..path_recoil import counter
from ..rotated_chart import chart
from . import continuum, wall

NODES = 1024


def probe(ports, pitch):
    z = ports.positions[:, 2]
    depth = z-z.min()
    column = np.tile(np.exp(-pitch*depth), 2)
    tags = np.array([[1., 1.], [-1j, 1j]])
    return np.kron(tags, column[:, None])/np.linalg.norm(column)/np.sqrt(2)


def overlap(q, x, maximum, mass):
    """Opening and return on a B-seat question, summed over all bands."""
    u = np.pi*(np.arange(NODES)+.5)/(2*NODES)
    energy = np.hypot(mass, maximum*np.cos(u))
    weight = (1+mass/energy)/2
    table = np.column_stack((weight, weight*np.exp(-1j*continuum.STOP*energy)))
    series = dct(table, type=2, axis=0)/NODES
    series[0] /= 2
    prev = x
    adj = q.conj().T.tocsr()

    def scale(y):
        return (2/maximum**2)*(q @ (adj @ y))-y

    current = scale(x)
    moments = np.empty((NODES, x.shape[1]))
    moments[0] = 1.
    for i in range(1, NODES):
        m = np.einsum("ij,ij->j", x.conj(), current)
        if max(abs(m.imag)) > 1e-10 or max(abs(m)) > 1+1e-10:
            raise ValueError("Check spectral weights")
        moments[i] = m.real
        prev, current = current, 2*scale(current)-prev
    accepted, phase = series.T @ moments
    return dict(accepted=accepted.real, quadratures=np.column_stack((phase.real, phase.imag)))


def compare(ports):
    size, gain = fork.capacity(ports.limit)
    m = spatial.bills(fork.Fork(size, None), gain, 0.)[1]
    x = probe(ports, wall.PITCH)
    k = np.array([wall.PITCH, 0., 0.])
    out = {}
    for name, ordinary in (("tangent", True), ("counter", False)):
        q = counter.coupled(ports, k, endpoint=ordinary)
        row = overlap(q, x, ports.limit, m)
        if ordinary:
            # Remove the ordinary endpoint phase to recover the exact resting projector.
            phase = np.tile(np.exp(1j*(ports.positions @ k)), 4)
            constant = phase.conj()[:, None]*counter.constant(ports)
            if np.linalg.norm(q.conj().T @ constant) > 1e-11:
                raise ValueError("Check the resting subspace")
            row["rest"] = np.linalg.norm(constant.conj().T @ x, axis=0)**2
        else:
            np.testing.assert_allclose(*row["quadratures"], rtol=0, atol=1e-10)
        out[name] = row
    return out


def run():
    data = survey.recover()
    parent = transport.build(data, True)
    second = transport.build(data, False)
    for name in ("positions", "targets", "directions", "reports", "weights"):
        np.testing.assert_array_equal(getattr(parent, name), getattr(second, name))
    i, = np.flatnonzero(parent.reports == 5854)
    part, _ = chart.restrict(parent, i, chart.actions(parent))
    results = {len(a.reports): compare(a) for a in (part, parent)}
    homes = {}
    for home in data.homes:
        rng = np.random.default_rng([2026120202, home, 22])
        homes[home] = {size: {name: wall.compare_tags(rng, row) for name, row in rows.items()}
                       for size, rows in results.items()}
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES, pitch=wall.PITCH,
                tags=wall.TAGS, spectra=results, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
