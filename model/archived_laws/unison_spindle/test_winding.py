"""Cross-check clocks on each exchange path and at an independent fraction."""
import json
from math import pi

from flint import arb, ctx
import numpy as np
import pytest
from scipy.linalg import eigh
from scipy.stats import binom

from ..unison import candidate
from . import law, spacing, winding
from .clock import HERE


ARCHIVE = json.loads((HERE/'manifest.json').read_bytes())
SAVED = json.loads((HERE/'winding.json').read_bytes())


def certify(size, depth, n, model):
    """Use the absolute phases and times, with extra precision for cancellation."""
    with ctx.workprec(192):
        x = arb.pi()/6
        rho = (3+arb(5).sqrt())/2
        long = x+2*arb.pi()*model['turns']
        k = long*2*arb.pi()/arb(3).log()
        radius = (size*6*arb(3).sqrt()/(16*arb.pi())).sqrt()
        z = k*radius
        chi = z.asinh()
        lapse = 1/chi.cosh()
        assert k/(depth*20) > 2*chi
        assert abs(float(2*chi/k)/model['central_return']-1) < 1.e-12
        residue = long*rho-x*rho-2*arb.pi()*winding.fibonacci(n+2)
        assert abs(float(residue)/model['phase_error']-1) < 1.e-12
        assert abs(residue) < (arb('0.000003378') if n == 30 else arb('1.816e-12'))
        for label, p in model['profiles'].items():
            i, j = map(int, label.split('-'))
            assert p['whole_turns']*20 == (j-i)*model['turns']
            assert p['opening'] == (i == 0)
            angle = p['opening']*x+2*arb.pi()*p['whole_turns']
            target = k*lapse*angle/long
            # Evaluate time of the proposed path directly in terms of its speed.
            def excess(factor):
                v = 1-arb(p['one_minus_speed'])*factor
                waiting = k*(j-i)/20-2*chi/v
                assert 0 < v < 1 and waiting > 0
                return waiting*lapse+2*(1-v*v).sqrt()/v*(chi.tanh().asin())-target
            assert excess(arb('0.999999')) < 0 < excess(arb('1.000001'))
        # Calculate the half-period detector with the unwrapped angles.
        b = 2*arb(5).sqrt()/10
        axis = (1-b)/2
        p = ((axis+(1-axis)*(long/2).cos()+(rho*long/2).cos())**2
             + ((1-axis)*(long/2).sin()+(rho*long/2).sin())**2)/4
        assert abs(float(p)-model['halfway_plus']) < 1.e-12


@pytest.mark.parametrize('key', ARCHIVE)
def test_paths(key):
    record = SAVED[key]
    info, tape, signs, _ = spacing.receive(HERE/'records'/key)
    legs, depth = winding.plan(info)
    # Independent slot order on the original receipt. Walk each hand through
    # its actual exchanges. A hand may meet more or fewer than three partners.
    visits, pairs, _, _, _ = candidate.appointments(info)
    groups = spacing.sphere._layers(pairs, visits, True)
    codes = spacing.sphere._codes(info).reshape(len(legs), -1, 3).astype(int)
    elapsed = np.zeros_like(signs, dtype=int)
    opening = elapsed.copy()
    for _, i, j, a, b in groups:
        assert np.array_equal(legs[i, a+1], legs[j, b+1])
        for who, slots in ((i, a), (j, b)):
            elapsed[:, who] += legs[who, slots+1]-legs[who, slots]
            opening[:, who] += legs[who, slots] == 0
        words = codes[i, :, a].T
        swap = ((words//27 != words//3 % 3) & ((words//27+words//9 % 3) % 2 == 1))
        for values in (elapsed, opening):
            u, v = values[:, i], values[:, j]
            values[:, i] = np.where(swap, v, u)
            values[:, j] = np.where(swap, u, v)
    assert np.all(elapsed+20-legs[:, -2] == 20) and np.all(opening == 1)
    delay = winding.radar.seal_clock.distances(info['neighbors']).max(1)+1
    gaps = np.concatenate([np.diff([0, *(np.flatnonzero(bits)+1), len(bits)+lag])
                           for bits, lag in zip(signs.T, delay)])
    assert gaps@gaps == record['squared_ages']
    out = winding.report(key, ARCHIVE[key])
    for n in winding.ORDERS:
        model = record['models'][str(n)]
        certify(len(legs), depth, n, model)
        for field in ('active_loss', 'own_seal_loss', 'seals_loss', 'tv_upper'):
            assert abs(model[field]-out['models'][str(n)][field]) < 1.e-8


def test_gate():
    # Diagonalize the actual five-level instrument and integrate its response.
    eigen, basis = eigh(law.G)
    reset = winding.clock.reader.RESET
    w = abs(basis.conj().T @ reset)**2
    times = (np.arange(10000)+.5)/10000
    p = abs(np.exp(-1j*pi/6*times[:, None]*eigen) @ w)**2
    g = winding.gate()
    assert abs(p.mean()-g['ordinary']) < 1.e-9
    assert g['fast_upper'] < .46 and g['ordinary'] > .914
    assert abs(g['false_fast']-binom.cdf(21, 32, g['ordinary'])) < 1.e-12
    assert abs(g['false_ordinary_upper']-binom.sf(21, 32, g['fast_upper'])) < 1.e-12
    assert sum(x['squared_ages'] for x in SAVED.values()) == 9215620
    for n, upper in [('30', .00513), ('60', 2.76e-9)]:
        assert sum(x['models'][n]['tv_upper']**2 for x in SAVED.values()) < upper**2
