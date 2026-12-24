"""Check the phase representation, current preservation and changes of impulse."""
import numpy as np

from ..chime import ports
from ..unison_loom import reader, balance
from . import relay_turn, relay_echo, round_trip as rt
from .test_round_trip import data
from .test_thermal import compare, saved


def ordinary(p, odd=False, delay=False):
    """Use physical links and actual transfers, without moving phases to loops."""
    a, b, m = p['sent'], p['returned'], p['mesh']
    z, J = rt.inputs(p, a, b)
    other = rt.inputs(p, 7-a, b)[0]
    links = [reader.pulses(ports.H[m.port], x) for x in (z, other)]
    fields = [np.zeros_like(U) for U in links]
    B = 6*p['C']/abs(p['C']).sum(axis=0)
    rates, closes = [], []
    pending = 0.
    for k, gain in enumerate(J):
        stats = [reader.loops_and_gradient(m, link) for link in links]
        rates.append(stats[0][0])
        difference = 0.
        now = np.flatnonzero(p['k'] == k)
        if len(now):
            cols = p['ends'][now].ravel()
            signals = np.stack([relay_echo.source(r[cols]) for r, _ in stats])
            if odd:
                # Evaluate the opposite transfer directly by changing the link.
                changed = []
                for link in links:
                    version = link.copy()
                    ids = p['edges'][now]
                    correction = (1-2*rt.WORDS[b, now])[:, None, None]*reader.Y
                    version[ids] = link[ids] @ reader.drift(correction)
                    r, _ = reader.loops_and_gradient(m, version)
                    changed.append(relay_echo.source(r[cols]))
                signals = (signals-np.stack(changed))/2
            difference = ((B[:, cols] @ (signals[1]-signals[0]))/2)[:, None, None]*reader.Y
        for j, (_, grad) in enumerate(stats):
            correction = (difference-pending)*(1-2*j)
            fields[j] += gain[:, None, None]*reader.Y-reader.H*(grad+correction)
            links[j] = links[j] @ reader.drift(fields[j])
        pending = difference if delay else 0.
        closes.append(fields[0][:, :3, :3].trace(axis1=1, axis2=2).imag)
    return np.array(rates), np.array(closes)


def test_local_rotation():
    info, tape, signs, p = data('L2-8093')
    a, b = p['sent'], p['returned']
    setup = relay_turn.prepare(info, p)
    for i, j in [(a, b), (7-a, 7-b), (a, 7-b)]:
        rate, close, _ = relay_turn.twisted(p, setup, i, j)
        direct, held = rt.predict(p['mesh'], *rt.inputs(p, i, j))
        # At an active marker the electric report at the remote edge has
        # a known half-step difference before the compensating impulse.
        close[p['k']-1, p['edges']] += rt.WORDS[j]-.5
        assert np.max(abs(rate-direct)) < 1.e-6
        assert np.max(abs(close-held)) < 1.e-6
    D = balance.design(info)[0]
    for odd, delay in ((False, False), (True, False), (False, True)):
        r, e = ordinary(p, odd=odd, delay=delay)
        rate, close, _ = relay_turn.twisted(p, setup, a, b, incoming=not odd,
                                             replace=.5, restore=delay)
        close[p['k']-1, p['edges']] += rt.WORDS[b]-.5
        assert np.max(abs(r-rate)) < 1.e-6
        assert np.max(abs(e-close)) < 1.e-6
        observed = rt.inputs(p, a, b)[1]
        assert np.max(abs((e-observed.cumsum(axis=0))@D.T)) < 1.e-7


def test_interaction():
    result = relay_turn.report()
    compare(result, saved('relay_turn'))
    assert result['simultaneous']['average']['gain'] < np.log(20)
    assert result['simultaneous']['delay_1']['gain'] > np.log(20)


def test_reflection():
    value = relay_echo.report()
    compare(value, saved('relay_echo'))
    assert value['slopes']['sender']['z'] > 10.
    assert abs(value['slopes']['projection']['z']) < 1.
    assert value['simultaneous']['late']['gain'] > np.log(20)
