"""Direct local propagation, withheld draws and comparison receipts."""
import json
import numpy as np
import pytest

from ..chime import ports
from ..unison import observer
from ..unison_dwell.read import receive
from ..unison_loom import reader
from . import clock, law, seal, meeting
from .clock import HERE, LOW, RHO


def direct(info, tape, signs, gap, angle):
    m = reader.layout(info)
    hand = np.tile(reader.RESET, (m.n, 1))
    tick = (law.BASIS*np.exp(-1j*angle*law.FREQUENCIES)) @ law.BASIS.conj().T
    for k, fired in enumerate(signs):
        hand = hand @ tick.T
        z = (tape['lo'][k]-tape['hi'][k])/np.sqrt(12)
        c = np.expm1(1j*z)[:, None, None]
        u = np.eye(5)+c*ports.P[m.port]+c.conj()*ports.Q[m.port]
        # A crossing triggers an unconditional reset. Omit its erased input.
        for edges in m.visits:
            a, b = m.pair[edges].T
            hand[a] = (u[edges] @ hand[a, :, None])[..., 0]
            hand[b] = (reader.adjoint(u[edges]) @ hand[b, :, None])[..., 0]
        hand[fired != 0] = reader.RESET
    for step in range(gap.max()):
        hand[gap > step] = hand[gap > step] @ tick.T
    return abs(hand[:, 0]+np.where(np.arange(m.n) % 2, -1j, 1)*hand[:, 3])**2/2


def test_predictions_and_comparison():
    reference = json.loads((HERE/'meeting.json').read_bytes())
    local = json.loads((HERE/'seal.json').read_bytes())
    for key, spec in json.loads((HERE/'manifest.json').read_bytes()).items():
        d, stopped, delay = seal.read(key, spec)
        info, tape, signs, _ = receive(HERE/'records'/key)
        p = direct(info, tape, signs, delay, LOW)
        assert np.allclose(p, abs(clock.amplitude(d, LOW, RHO*LOW))**2, atol=1.e-10, rtol=0)
        assert np.allclose(p, np.array(local[key]['rows'])[:, 3], atol=1.e-10, rtol=0)
        assert np.array_equal(d['plus'], np.array(local[key]['rows'])[:, 5])
        # A separate audit of which random draws the instrument used.
        rng = np.random.default_rng([int(key.split('-')[1]), 638])
        rng.random(spec['signs'])
        order = np.argsort(delay, kind='stable')
        assert np.array_equal(d['plus'][order], rng.random(len(p)) < p[order])
        assert np.any((stopped['age'] == 0) & ~d['plus'] & (np.arange(len(p)) % 2 == 0))
        got = meeting.experiment(key, spec)
        assert got['comparison_sha256'] == reference[key]['comparison_sha256']
        assert got['arrivals'] == reference[key]['arrivals']
        if key.startswith('L2'):
            assert got['joint_remaining'] == ([0] if key in ('L2-6093', 'L2-7093') else [0, 55])
            assert got['remaining'] == ([0, 34] if key == 'L2-6093' else [0, 55])
            test = got['joint']['55']
            assert test['log_gain_lower'] == pytest.approx(reference[key]['joint']['55']['log_gain_lower'], abs=1.e-5)
            x = test['best_sample']
            high = (x+2*np.pi*55)*RHO
            ps = direct(info, tape, signs, delay, x+2*np.pi*55)
            assert np.allclose(ps, abs(clock.amplitude(d, x, high))**2, atol=1.e-9, rtol=0)
            active = clock.observations(key, spec['receipts'])
            gain = clock.score(active, LOW, RHO*LOW)-clock.score(active, x, high)
            assert gain < np.log(20)
            extra = np.where(d['plus'], p/ps, (1-p)/(1-ps))
            assert gain+np.log(extra).sum() == pytest.approx(test['log_gain_sample'], abs=1.e-6)
            assert test['log_gain_lower'] <= test['log_gain_sample']


def test_tamper():
    path = HERE/'records'/'L1-6092'
    log = json.loads((path/'home.json').read_bytes())
    with np.load(path/'pass.npz', allow_pickle=False) as tape, np.load(
            path/'versions.npz', allow_pickle=False) as book:
        book = dict(book)
        packets = list(observer.packets(log, dict(tape), book))
        records = list(meeting.capsules(log, book))
    with pytest.raises(ValueError, match='missing comparison'):
        meeting.compare_inbox(packets, records[:-1])
    records[7]['mark'] *= -1
    with pytest.raises(ValueError, match='seal'):
        meeting.compare_inbox(packets, records)
