"""Check every sign forecast and bound what the two arms could distinguish."""
import numpy as np

from ...unison_loom import reader
from .. import clock_trial, overlap_clock
from ..registration import terminal

ORDERS = np.arange(17, 65)/16


def origins(info, data, mask, owner, roles):
    """Rebuild the order of the signs by following the exchange permutation."""
    origin, _ = clock_trial.routes(info, reader.layout(info), data, mask[:len(owner)])
    np.testing.assert_array_equal(roles, owner[data['write']-1, origin])
    for arm in (1, 2):
        if data['age'][abs(roles) == arm].sum() != np.count_nonzero(abs(owner) == arm):
            raise ValueError('incorrect number of free turns')


def replay(info, tape, angles, mask):
    """Use lower transactions, projector rotations and the full incidence matrix."""
    stop = terminal.WIDTH
    controls = (tape['lo']-tape['hi'])[:stop]
    grid, ask, links, move, power = overlap_clock.prepare(info, controls, stop=stop)
    if not np.array_equal(mask[:stop], ask):
        raise ValueError('different detector addresses')
    rates = [np.ones_like(power)]
    for x in (power, np.pad(power[:-1], ((1, 0), (0, 0)))):
        u, w = np.polynomial.legendre.leggauss(48)
        s = (1+u)/2
        a = np.exp(-x/48)
        b = np.exp(-x[..., None]*(s*s/(24*(1+s*s))))@(w/2)
        rates.extend((a, b, a/np.mean(a), b/np.mean(b)))
    durations = np.repeat(np.stack(rates), len(angles), axis=0)
    low, high = np.tile(angles, (len(rates), 1)).T
    p = overlap_clock.propagate(grid, ask, links, move, controls,
                                durations*low[:, None, None], durations*high[:, None, None])
    return p.T.reshape(-1, len(rates), len(angles))


def moments(p, q):
    """Log moments under q of the ordinary over electrical likelihood ratio."""
    if not (np.all((0 < p) & (p < 1)) and np.all((0 < q) & (q < 1))):
        raise ValueError('two interior forecasts required')
    a, b = np.log(p), np.log1p(-p)
    up, down = a-np.log(q), b-np.log1p(-q)
    return np.stack([np.logaddexp(a+t*up, b+t*down).sum(axis=0) for t in ORDERS-1])


def ceiling(values, size=.001):
    """Power of any test on the two arms, conditional on their settings."""
    shape = (len(ORDERS),)+(1,)*(values.ndim-1)
    s = ORDERS.reshape(shape)
    return np.exp(np.minimum(0., ((values+(s-1)*np.log(size))/s).min(axis=0)))
