"""Cross-check the drift reader with endpoint words, explicit errors and local hands."""
import json
from pathlib import Path

import numpy as np
import pytest

from ...chime import ports, sphere
from ...unison_loom import balance, carrier, reader
from .. import clock, clock_trial as trial
from . import instruments as meter, read, uniformity

HERE = Path(__file__).parent


def test_replay():
    got = read.report()
    expected = json.loads((HERE/'comparison.json').read_bytes())
    assert got['received'] == expected['received']
    assert got['manifests'] == expected['manifests']
    for row, ref in zip(got['uniformity'], expected['uniformity'], strict=True):
        for label in ('position', 'direction', 'joint'):
            for k, x in ref[label].items():
                assert row[label][k] == pytest.approx(x)
    for name in read.MANIFEST:
        q, b = got[name], expected[name]
        for k in ('scale','change','slopes','acceleration'):
            np.testing.assert_allclose(q[k], b[k], atol=1.e-9, rtol=0.)
        assert q['change'][0] < 1 < q['change'][1] < 2
        assert q['acceleration'][0] < 0 < q['acceleration'][1]
        for x, y in zip(q['windows'], b['windows'], strict=True):
            for k in y:
                np.testing.assert_allclose(x[k], y[k], atol=1.e-9, rtol=0.)
            assert abs(x['nominal_z']) < meter.Z
            assert x['angle'][0][0] < clock.LOW < x['angle'][0][1]
            if x['labels'][0] > 10:
                assert x['fixed_angle'][0][0] == 0


def direct_field(info, tape, start, b):
    """Use upper homes, two differences of reported values and a direct variance."""
    m = reader.layout(info)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    right = words[m.pair[:,1], :, m.slot[:,1]].T
    f = right//27-right//3 % 3
    o = (tape['lo']+tape['hi'])/2
    state = (o[1:]+tape['close'][:-1])/2
    end = start+meter.WIDTH
    before = np.vstack([np.zeros(state.shape[1]), state[:-1]])
    x = (f[:-1]+before-state)[start:end]
    loops = balance.loops(info, balance.design(info)[0])
    B = loops*(6/abs(loops).sum(0))
    y = (tape['rate'][start:end]@np.array([0., .4, 0., -.6]))@B.T
    D = np.eye(len(x), len(x)+1, k=1)-np.eye(len(x), len(x)+1)
    if start == 0:
        D[0, 0] = 0
    K = 1.5*D@D.T
    W = np.linalg.solve(np.linalg.matrix_power(K+np.eye(len(K)), 2),
                        K@y+1.56*b*x@B@B.T)
    var = 1.5*np.sum((D.T@W)**2)+1.56*b*b*np.sum((W@B)**2)
    return np.sum(W*(b*y-x))/np.sqrt(var)


def test_other_end_and_free_hand():
    base = clock.HERE/'clock_replica'
    key = 'L2-106093'
    info, tape, signs = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    data, moments = meter.records(info, tape, signs)
    for start, row in zip(meter.WINDOWS, moments, strict=True):
        for b in (-.2, 0., .333, .7, 1.5):
            assert meter.residual(row, b) == pytest.approx(direct_field(info, tape, start, b))
        d = meter.select(data, start)
        for spindle in (False, True):
            a = .647
            p, dp = meter.probability(d, np.array([a-1.e-6, a, a+1.e-6]), spindle)
            np.testing.assert_allclose((p[:,2]-p[:,0])/2.e-6, dp[:,1], atol=2.e-8)
            stationary = d[d['stay']]
            actual = meter.probability(stationary, np.array([a]), spindle)[0][:,0]
            direct = fixed_home(info, tape, stationary, a, spindle)
            np.testing.assert_allclose(actual, direct, atol=1.e-11, rtol=0.)


def fixed_home(info, tape, data, angle, spindle):
    """Local reference. No fields, link replay, other signs or changed addresses."""
    m = reader.layout(info)
    edges = np.empty((m.n,3), int)
    directions = np.empty_like(edges)
    for e, (pair, slots) in enumerate(zip(m.pair, m.slot, strict=True)):
        edges[pair, slots] = e
        directions[pair, slots] = [1,-1]
    generator = np.diag([0., 0., 0., 1., 1.])
    if spindle:
        generator = ports.H[1]+ports.H[ports.OPPOSITE[1]]+(1+clock.RHO)*generator
    g, v = np.linalg.eigh(generator)
    tick = (v*np.exp(-1j*g*angle))@v.conj().T
    ans = []
    for row in data:
        i = row['receiver']
        hand = reader.RESET.copy()
        for t in range(row['write']-row['age'], row['write']):
            hand = tick@hand
            for edge, sign in zip(edges[i], directions[i], strict=True):
                z = sign*(tape['lo'][t,edge]-tape['hi'][t,edge])/np.sqrt(12)
                r, w = np.linalg.eigh(ports.H[m.port[edge]])
                hand = w@(np.exp(1j*r*z)*(w.conj().T@hand))
        p = abs(hand[0]+(-1j if i%2 else 1)*hand[3])**2/2
        ans.append(p if row['plus'] else 1-p)
    return ans


def test_growing_steady_and_contracting_controls():
    def case(b):
        return [dict(angle=[[1.,1.]],kick=[[v,v]]) for v in b]
    accelerating = read.differences(case([1., .5, .25]))
    assert accelerating['change'] == [4.,4.]
    assert accelerating['acceleration'][0] > 0
    assert read.differences(case([1.,1.,1.]))['change'] == [1.,1.]
    assert read.differences(case([1.,2.,3.]))['slopes'][0][1] < 0
    with pytest.raises(ArithmeticError):
        read.differences(case([1., 0., 1.]))


def test_spatial_calibration_and_rotation():
    """Rotate a measured graph frame. Inject known changes into a detector contrast."""
    base = clock.HERE/'clock_replica'
    key = 'L2-107093'
    info, _, _ = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    C = carrier.oriented(info)[0]
    xyz = carrier.spatial(C)[0]
    rotation = np.linalg.qr(np.array([[7.,1,2],[-2,5,4],[1,-1,4]]))[0]
    design = uniformity.features(C, xyz)
    other = uniformity.features(-C, xyz@rotation)
    rng = np.random.default_rng(945)
    w = rng.normal(size=(10, len(C)))
    k = meter.covariance(10)

    def check(f, signal):
        row = uniformity.project(f, w, signal, C, k, 1/3)
        return uniformity.summarize([[row]])[0]

    for label, col in [('position', 1), ('direction', 5)]:
        signal = w*design[:,col]
        a = check(design, signal)
        b = check(other, signal)
        assert a[label]['tail'] < .001
        for kind in a:
            assert a[kind]['square'] == pytest.approx(b[kind]['square'])


def test_field_response_rejects_reversal():
    base = clock.HERE/'clock_replica'
    key = 'L2-106093'
    info, tape, h = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    plus = meter.electric(info, tape, h != 0)
    minus = meter.electric(info, dict(tape, rate=-tape['rate']), h != 0)
    for x, y in zip(plus, minus, strict=True):
        assert meter.residual(x, 1/3) == pytest.approx(-meter.residual(y, -1/3))
        assert abs(meter.residual(y, 1/3)) > meter.Z
