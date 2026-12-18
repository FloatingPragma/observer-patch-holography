"""Independent inversions, pulse geometry, retimed hands and one-home predictions."""
from itertools import product

import numpy as np
import pytest
from scipy.special import logsumexp, softmax

from ..chime import ports, sphere
from ..unison_loom import axes, connection, reader, ruler
from . import clock, launch, launch_metric, launch_origin, launch_radius, launch_signal, launch_time
from .test_thermal import saved, compare, MANIFEST


def jacobian(z, order):
    def coord(values):
        return ruler.halves(np.tile(values, 2)[None, :], np.tile(order, 2)[None, :])[0][0]
    return np.stack([(coord(z+dz)-coord(z-dz))/2.e-5 for dz in 1.e-5*np.eye(3)])


def test_signed_branches_and_prior():
    shifts = 2*np.pi*np.array([w for w in product(range(-5, 6), repeat=3) if sum(w) % 2 == 0])
    count = 0
    for key, expected in MANIFEST.items():
        info, tape, _, pack = launch.sample(key, expected)
        m = reader.layout(info)
        data = ruler.settings(info, tape['lo'][0], tape['hi'][0])
        code = sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], 0, m.slot[:, 0]].astype(int)
        total = code//27+code//9 % 3
        opening = tape['lo'][0]-tape['hi'][0]
        assert np.array_equal(total//2+(total % 2)*(opening > 0), code//3 % 3)
        all_edges = np.concatenate([v['edges'] for v in pack])
        assert len(set(all_edges)) == len(all_edges)
        for v in pack:
            count += 1
            j = list(data['faces']).index(v['corner'])
            e = v['edges']
            lower = total[e]//2
            parity = total[e] % 2
            required = code[e]//3 % 3
            sign = np.sign(data['z'][j, :3]*opening[e])
            scores, volume = [], []
            for turns in v['alternatives']:
                assert np.array_equal(lower+parity*(turns > 0), required)
                z = sign*turns
                unit = np.eye(2)
                for phi, axis in zip(z, v['order'], strict=True):
                    unit = axes.turn(ports.M[axis], phi) @ unit
                assert np.allclose(unit, axes.unitary(v['x']), atol=2.e-11, rtol=0.)
                D = jacobian(z, v['order'])
                G = D @ D.T
                assert abs(4*G[0, 1]+1/np.sqrt(5)) < 1.e-9
                volume.append(np.sqrt(np.linalg.det(G)))
                options = turns+shifts
                ok = np.all(lower+parity*(options > 0) == required, axis=1)
                scores.append(logsumexp(-.5*(options[ok]**2).sum(axis=1)))
            assert abs(volume[0]-volume[1]) < 1.e-9
            assert np.max(abs(softmax(scores)-v['prior'])) < 1.e-11
            actual = launch.identify(v, opening)
            assert np.max(abs(np.exp(1j*v['alternatives'][actual])-
                              np.exp(1j*opening[e]/np.sqrt(12)))) < 1.e-10
    assert count == 360
    with pytest.raises(ValueError):
        launch.roots((0, 1, 1), np.array([1., 0., 0., 0.]))


def test_predictions_and_front():
    result = launch_signal.report()
    compare(result, saved('launch_signal'))
    geometry = launch_metric.report()
    compare(geometry, saved('launch_metric'))
    for key, row in result['spheres'].items():
        assert max(row['checks'].values()) < 1.e-12
        assert min(geometry[key]['doublet']) > .3
        assert geometry[key]['error'] < 2.e-12
    assert result['randomization']['loop']['calls'] == 8
    assert result['randomization']['hand']['calls'] == 7


def test_local_answers():
    out = launch_origin.report()
    compare(out, saved('launch_origin'))
    for key, expected in MANIFEST.items():
        info, tape, _, pack = launch.sample(key, expected)
        for home, row in zip((0, len(info['faces'])-1), out['histories'][key], strict=True):
            assert row['home'] == home
            assert row['corners'] == info['faces'][home]
            assert min(row['distances']) >= 2
            assert np.dot(row['prior'], np.asarray(row['joint']['posterior'])/row['prior']) == pytest.approx(1.)
            assert np.max(abs(np.array(row['joint']['trace'][:2]))) < 2.e-12
        if key != 'L2-6093':
            continue
        group = launch_origin.select(info, 0, pack)
        first = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
        with pytest.raises(ValueError, match='erased'):
            launch_origin.prediction(info, 0, group, first)
        for v, _ in group:
            first[v['edges']] = np.nan
        means, prior = launch_origin.prediction(info, 0, group, first)
        # Rebuild all three hidden turns on all three launches by spectral
        # exponentiation. Use the independent loop and drift implementation.
        m = reader.layout(info)
        mesh = connection.Mesh(info)
        w, V = np.linalg.eigh(ports.H[m.port])
        code = sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], :24, m.slot[:, 0]].astype(int).T
        contacts, corners = launch_origin.layout(info, 0)
        for idx, bits in enumerate(launch_origin.WORDS):
            phase = first.copy()
            for bit, (v, _) in zip(bits, group, strict=True):
                phase[v['edges']] = v['alternatives'][bit]
            link = (V*np.exp(1j*w*phase[:, None])[:, None]) @ connection.adj(V)
            field = np.zeros_like(link)
            for k, c in enumerate(code):
                loops, grad = mesh.evaluate(link)
                link, field = mesh.step(link, field, c//3 % 3-c//27, grad)
                y = np.r_[connection.channels(loops)[corners].ravel(), connection.central(field)[contacts]]
                assert np.max(abs(y-means[idx, k])) < 2.e-8
        assert abs(prior.sum()-1) < 1.e-12


def direct(info, diff, lag, duration):
    """Evolve every hand with a changed terminal clock and a shifted link."""
    m = reader.layout(info)
    ask = launch_signal.mask(info)
    t = min(len(ask), 24)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    psi = np.tile(reader.RESET, (m.n, 1))
    P = np.zeros((t, m.n))
    step = np.einsum('k,kij->ij', np.exp(1j*launch_time.OMEGA), launch_time.AXES)
    terminal = np.einsum('k,kij->ij', np.exp(1j*duration*launch_time.OMEGA), launch_time.AXES)
    for k in range(t-1):
        turns = reader.pulses(ports.H[m.port], diff[k]/np.sqrt(12))
        if k == 0:
            link = turns
            field = np.zeros_like(link)
        code = words[m.pair[:, 0], k, m.slot[:, 0]]
        gain = code//3 % 3-code//27
        swap = (gain != 0) & ((code//27+code//9 % 3) % 2 == 1)
        after = field+gain[:, None, None]*reader.Y-reader.H*reader.loops_and_gradient(m, link)[1]
        shifted = link @ reader.drift(lag*(field if lag < 0 else after))
        psi[ask[k]] = psi[ask[k]] @ terminal.T
        psi[~ask[k]] = psi[~ask[k]] @ step.T
        for stage in m.visits:
            i, j = m.pair[stage].T
            psi[i] = (turns[stage] @ psi[i, :, None])[..., 0]
            psi[j] = (reader.adjoint(turns[stage]) @ psi[j, :, None])[..., 0]
            moved = stage[swap[stage]]
            a, b = m.pair[moved].T
            psi[a], psi[b] = ((reader.adjoint(shifted[moved]) @ psi[b, :, None])[..., 0],
                              (shifted[moved] @ psi[a, :, None])[..., 0])
        P[k] = abs(psi[:, 0]+np.where(np.arange(m.n) % 2, -1j, 1)*psi[:, 3])**2/2
        psi[ask[k]] = reader.RESET
        field = after
        link = link @ reader.drift(field)
    return P


def test_drift_and_terminal_phase():
    key = 'L2-6093'
    info, tape, signs, pack = launch.sample(key, MANIFEST[key])
    choice = max(pack, key=lambda v: v['score'])
    d = launch.depth(reader.layout(info), choice)[1]
    h = d[np.array(info['faces'])].min(axis=1)
    diff = (tape['lo']-tape['hi'])[:clock.STOP]
    rows = launch_time.crossing(info, diff, h)
    ix = rows['write']-1, rows['end']
    for x, y in [(-1., 1.), (-.432, .84), (0., 0.), (.62, 1.04), (1., 2.)]:
        data = launch_time.likelihood_data(rows, signs[ix], int(x >= 0))
        p = direct(info, diff, x, y)[ix]
        expect = np.log(np.where(signs[ix] > 0, p, 1-p)).sum()
        score, upper = launch_time.value(data, x, y, .01)
        assert abs(score-expect) < 1.e-6
        for a, b in product([-.01, .01], repeat=2):
            assert launch_time.value(data, x+a, y+b)[0] <= upper


def test_joint_profile():
    out = launch_time.report()
    compare(out, saved('launch_time'))
    assert out['cover']['count'] == 3440
    assert out['cover']['upper'][0] < 1 and out['cover']['lower'][0] > -1
    assert out['cover']['lower'][1] < 1 < out['cover']['upper'][1]


def test_radius_identity_and_station_clocks():
    result = launch_radius.report()
    expected = saved('launch_radius')
    # An unobserved home may have several equally good assignments.
    for key in MANIFEST:
        for item in (expected, result):
            h = item['histories'][key].pop('best_homes')
            assert len(h) == len(set(h)) and 0 not in h
    compare(result, expected)
    key = 'L2-6093'
    info, tape, signs, pack = launch.sample(key, MANIFEST[key])
    m = reader.layout(info)
    homes = launch_radius.paths(m, pack)[1]
    angles = np.full(m.n, clock.LOW)
    angles[homes] *= abs(np.array([v['x'][0] for v in pack]))
    # Forward all hands, including exchanges and resets, with their own
    # home angle. No path inversion or phase polynomial in this calculation.
    hand = np.tile(reader.RESET, (m.n, 1))
    pulses = (tape['lo']-tape['hi'])[:clock.STOP]
    pred = reader.replay(info, dict(lo=pulses/2, hi=-pulses/2), signs, stop=24, report=True)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    hits = []
    for k in range(24):
        fixed = hand[:, :3] @ clock.AXIS
        hand[:, :3] = fixed+np.exp(-1j*angles[:, None])*(hand[:, :3]-fixed)
        hand[:, 3:] *= np.exp(-1j*angles[:, None]*clock.RHO)
        turns = reader.pulses(ports.H[m.port], pulses[k]/np.sqrt(12))
        for stage in m.visits:
            i, j = m.pair[stage].T
            hand[i] = (turns[stage] @ hand[i, :, None])[..., 0]
            hand[j] = (reader.adjoint(turns[stage]) @ hand[j, :, None])[..., 0]
            code = words[i, k, m.slot[stage, 0]]
            move = stage[(code//27 != code//3 % 3) & ((code//27+code//9 % 3) % 2 == 1)]
            a, b = m.pair[move].T
            link = pred['U'][k, move]
            hand[a], hand[b] = ((reader.adjoint(link) @ hand[b, :, None])[..., 0],
                                (link @ hand[a, :, None])[..., 0])
        end = np.flatnonzero(signs[k])
        p = abs(hand[end, 0]+np.where(end % 2, -1j, 1)*hand[end, 3])**2/2
        hits.extend(np.where(signs[k, end] > 0, p, 1-p))
        hand[end] = reader.RESET
    d = clock.design(info, pulses, signs[:clock.STOP])
    d = d[d['write'] <= 24]
    theta = angles[launch_radius.starts(info)[0]]
    p, slope = launch_radius.chance(d, theta)
    assert np.max(abs(p-hits)) < 1.e-10
    diff = (launch_radius.chance(d, theta+1.e-6)[0]-launch_radius.chance(d, theta-1.e-6)[0])/2.e-6
    assert np.max(abs(slope-diff)) < 1.e-6
