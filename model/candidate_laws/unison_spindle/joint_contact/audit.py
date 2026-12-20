"""Audit selections, probabilities and random draws by direct forward propagation."""

import numpy as np

from ...chime import ports, sphere
from ...unison.candidate import appointments
from ...unison_loom import reader
from .. import clock, law
from . import bounds, response


def direct(info, tape, signs, width=48):
    """Use upper transaction words, earliest batches and a separate link update."""
    grid = reader.layout(info)
    visits, pairs, order, _, _ = appointments(info)
    layers = sphere._layers(pairs, visits)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    edge = np.full(grid.n, -1)
    for k, (a, b) in enumerate(pairs):
        if visits[a][0] == b:
            edge[a] = order[k]
        if visits[b][0] == a:
            edge[b] = order[k]
    if (edge < 0).any():
        raise ValueError('incomplete first comparisons')
    orientation = np.where(np.arange(grid.n) < np.array(visits)[:, 0], 1, -1)
    hands = np.broadcast_to(reader.RESET[None, :, None], (grid.n, 5, 3)).copy()
    age = np.zeros(grid.n, int)
    rates = np.array([clock.LOW, clock.LOW*clock.RHO])
    probabilities, selected, origins = [], [], []
    for t in range(min(info['passes'], width)):
        delta = (tape['lo'][t]-tape['hi'][t])*np.sqrt(reader.S)/2
        q = np.expm1(1j*delta)[:, None, None]
        pulse = np.eye(5)+q*ports.P[grid.port]+q.conj()*ports.Q[grid.port]
        if t == 0:
            link = pulse.copy()
            field = np.zeros_like(pulse)
        u = words[grid.pair[:, 1], t, grid.slot[:, 1]]
        gain = u//27-u//3 % 3
        exchange = (gain != 0) & (abs(u//27-u//9 % 3) == 1)
        # Replace the first pulse at each home directly, before any exchange.
        z = delta[edge]*orientation
        w, v = np.linalg.eigh(z[:, None, None]*ports.H[grid.port[edge]]-rates[0]*law.G)
        drive = (v*np.exp(1j*w)[:, None, :])@reader.adjoint(v)
        hands[:, :, 1] = hands[:, :, 1]@law.STEP.T
        hands[:, 3:, 2] *= np.exp(-1j*clock.LOW)
        age += 1
        route = np.arange(grid.n)
        for ids, a, b, sa, sb in layers:
            e = order[ids]
            left = pulse[e]@hands[a]
            right = reader.adjoint(pulse[e])@hands[b]
            for home, slot, block in ((a, sa, left), (b, sb, right)):
                at = home[slot == 0]
                block[slot == 0, :, 0] = (drive[at]@hands[at, :, :1])[:, :, 0]
            hands[a], hands[b] = left, right
            swap = exchange[e]
            i, j, carry = a[swap], b[swap], link[e[swap]]
            hands[i], hands[j] = reader.adjoint(carry)@right[swap], carry@left[swap]
            age[i], age[j] = age[j], age[i]
            route[i], route[j] = route[j], route[i]
        ask = signs[0, t] != 0
        sites = np.flatnonzero(ask)
        amp = hands[sites, 0]+np.where(sites % 2, -1j, 1)[:, None]*hands[sites, 3]
        probabilities.append(abs(amp)**2/2)
        selected.append(age[sites] == 1)
        origins.append(route[sites])
        hands[sites] = reader.RESET[:, None]
        age[sites] = 0
        _, grad = reader.loops_and_gradient(grid, link)
        field += gain[:, None, None]*reader.Y-reader.H*grad
        link = link@reader.drift(field)
    keep = np.concatenate(selected)
    return np.vstack(probabilities), keep, np.concatenate(origins)[keep]


def verify(info, tape, signs, data, seed, width=48):
    prob, keep, origins = direct(info, tape, signs, width)
    report, home = np.nonzero(signs[0, :width])
    np.testing.assert_array_equal(data['start'], origins)
    np.testing.assert_array_equal(data['end'], home[keep])
    np.testing.assert_array_equal(data['report'], report[keep])
    model = response.Response(data)
    expected = np.column_stack((model.probability(clock.LOW, clock.RHO*clock.LOW),
                                bounds.separated(model, clock.LOW, clock.RHO*clock.LOW),
                                bounds.separated(model, 0., clock.LOW)))
    error = float(abs(expected-prob[keep]).max())
    if not error <= bounds.TOL:
        raise ArithmeticError('different sign forecasts')
    # Draw verification follows selection. No seed enters the receiver.
    for j, stream in enumerate((640, 638, 637)):
        draws = np.random.default_rng([seed, stream]).random(len(prob))
        answers = signs[j, report, home] > 0
        np.testing.assert_array_equal(draws < prob[:, j], answers)
        np.testing.assert_array_equal(draws[keep] < expected[:, j], data['answer'][:, j])
    return len(prob), error


def rotated_band(rows, rate):
    """Check the scalar enclosure by rotating the actual two triplet vectors."""
    ports0, z = rows['port'], rows['z']
    r, n = reader.RESET[:3], ports.N[1]
    t = rows['view'][:, :3]
    p = ports.P[ports0, :3, :3]
    v = p@n
    v = v-(v@n)[:, None]*n
    free = ports0 == 1
    v /= np.where(free, 1., np.linalg.norm(v, axis=1))[:, None]
    v[free] = 0.
    drive = reader.pulses(ports.H[ports0], z)@reader.RESET
    c = abs(np.sum(rows['view'][:, 3:]*drive[:, 3:], axis=1))
    u, w = t@n, np.sum(t*v, axis=1)
    f, g = n@r, v.conj()@r
    rest = t@r-u*f-w*g
    rest[free] = np.sum(t[free]*drive[free, :3], axis=1)-u[free]*f

    z = np.where(free, 0., z)
    safe = abs(z) < 5*rate
    z = np.where(safe, z, 0.)
    edges = np.linspace(-1/(2*rate+.4*z), 1/(2*rate-.4*z), 33)
    pad = (edges[-1]-edges[0])/64*(
        4*np.sqrt(.24)*abs(z)*(abs(u*g+w*f)+abs(u*f-w*g))+.48*z*z*abs(rest))
    lower, upper = np.ones(len(z)), np.zeros(len(z))
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        tilt = np.arctan(np.sqrt(.24)*z*(a+b))
        cos, sin = np.cos(tilt), np.sin(tilt)
        first = abs((cos*u+sin*w)*(cos*f+sin*g))
        second = abs((cos*w-sin*u)*(cos*g-sin*f)+rest*np.exp(1j*(.24*z*z*(a+b)-.6*z)))
        lower = np.minimum(lower, np.maximum.reduce(
            [first-second-c, second-first-c, c-first-second])-pad)
        upper = np.maximum(upper, first+second+c+pad)
    return (np.where(safe, np.maximum(lower, 0.)**2, 0.),
            np.where(safe, np.minimum(upper, 1.)**2, 1.))


def check_scores(data, decisions):
    """Independently form the forecast by diagonalizing the full five-mode drive."""
    x, y = bounds.calibration()['spindle']
    free = np.zeros((5, 5))
    free[:3, :3] = x*(np.eye(3)-clock.AXIS)
    free[3:, 3:] = y*np.eye(2)
    scores = np.zeros((len(decisions), data['answer'].shape[1]))
    for start in range(0, len(data), 4096):
        rows = data[start:start+4096]
        drive = rows['z'][:, None, None]*ports.H[rows['port']]-free
        values, basis = np.linalg.eigh(drive)
        amp = (rows['view'][:, None]@basis)[:, 0]*(reader.adjoint(basis)@reader.RESET)
        p = abs(np.sum(amp*np.exp(1j*values), axis=1))**2
        for i, decision in enumerate(decisions):
            low, high = rotated_band(rows, decision['rate'])
            q = np.clip(p, low-bounds.TOL, high+bounds.TOL)
            used = q != p
            sign = rows['answer'][used]
            def likelihood(a):
                return np.where(sign, a[used, None], 1-a[used, None])
            scores[i] += np.log(likelihood(p)/likelihood(q)).sum(axis=0)
    np.testing.assert_allclose(scores, [d['log_evidence'] for d in decisions],
                               rtol=0., atol=1.e-7)
