"""Loom hand phase from contacts, opening contrasts and delivered signs."""
import json

import numpy as np
from scipy.special import logsumexp

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from . import reader
from .law import BOOKINGS, HERE
from .score import WINDOW

GRID = 7200
DT = 2*np.pi/GRID
FIELDS = [('write', int), ('origin', int), ('end', int), ('age', int),
          ('offset', float), ('cross', complex), ('stay', bool)]


def design(info, diff, *, opening_only=False, stop=WINDOW):
    """Trace each incoming word, leaving the unknown doublet phase out."""
    mesh = reader.layout(info)
    t = min(info['passes'], stop)
    if diff.shape != (t, len(mesh.pair)):
        raise ValueError('need the booked prefix')
    codes = sphere._codes(info).reshape(mesh.n, -1, 3)[:, :t].astype(int)
    ask = (codes//27 != codes//3 % 3).any(axis=2).T
    generators = ports.H[mesh.port]
    left, slot = mesh.pair[:, 0], mesh.slot[:, 0]
    psi = np.tile(reader.RESET, (mesh.n, 1))
    E = np.zeros_like(generators)
    age = np.zeros(mesh.n, int)
    rows = []
    for k in range(t):
        turns = reader.pulses(generators, np.sqrt(reader.S)*diff[k]/2)
        if k == 0:
            U = turns.copy()
        code = codes[left, k, slot]
        gain = code//3 % 3 - code//27
        moved = (gain != 0) & ((code//27 + code//9 % 3) % 2 == 1)
        origin = np.arange(mesh.n)
        stay = ask[k].copy()
        age += 1
        for edges in mesh.visits:
            i, j = mesh.pair[edges].T
            psi[i] = (turns[edges] @ psi[i, :, None])[..., 0]
            psi[j] = (reader.adjoint(turns[edges]) @ psi[j, :, None])[..., 0]
            carry = edges[moved[edges]]
            a, b = mesh.pair[carry].T
            if not (ask[k, a].all() and ask[k, b].all()):
                raise ValueError('crossing without reset')
            stay[a] = stay[b] = False
            origin[a], origin[b] = origin[b], origin[a]
            psi[a], psi[b] = ((reader.adjoint(U[carry]) @ psi[b, :, None])[..., 0],
                              (U[carry] @ psi[a, :, None])[..., 0])
        end = np.flatnonzero(ask[k])
        source = origin[end]
        x = psi[end, 0]
        y = np.where(end % 2, -1j, 1)*psi[end, 3]
        block = np.empty(len(end), dtype=FIELDS)
        block['write'], block['origin'], block['end'] = k+1, source, end
        block['age'], block['stay'] = age[source], stay[end]
        block['offset'] = (abs(x)**2 + abs(y)**2)/2
        block['cross'] = x.conj()*y
        rows.append(block)
        psi[end], age[end] = reader.RESET, 0
        if not opening_only and k+1 < t:
            _, gradient = reader.loops_and_gradient(mesh, U)
            E += gain[:, None, None]*reader.Y - reader.H*gradient
            U = U @ reader.drift(E)
    return np.concatenate(rows)


def observations(key, manifest, *, independent=False, stop=WINDOW):
    info, tape, signs, receipt = receive(HERE/'records'/key)
    if receipt != manifest[key]['receipts']:
        raise ValueError('wrong deliveries')
    d = design(info, tape['lo'][:stop]-tape['hi'][:stop], opening_only=independent, stop=stop)
    mask = signs[:stop] != 0
    if not np.array_equal(np.array(np.nonzero(mask)), [d['write']-1, d['end']]):
        raise ValueError('wrong trigger or order')
    out = np.empty(len(d), dtype=FIELDS+[('plus', bool)])
    for name in d.dtype.names:
        out[name] = d[name]
    out['plus'] = signs[:stop][mask] > 0
    if independent:
        # No link evolution. Any hand moved after the first write is
        # unusable, and is always measured and reset within that write.
        return out[(out['write']==1) | out['stay']]
    return out


def plus(d, phase):
    return d['offset'] + np.real(d['cross']*np.exp(-1j*phase))


def score(d, theta):
    p = plus(d, d['age']*theta)
    with np.errstate(divide='ignore'):
        return float(np.log(np.where(d['plus'], p, 1-p)).sum())


def curve(d, grid):
    """Log probability and an upper bound throughout each half-step cell."""
    age = d['age']
    base = np.where(d['plus'], d['offset'], 1-d['offset'])
    c = np.where(d['plus'], d['cross'], -d['cross'])
    # Reuse trig values for equal ages.
    ages, index = np.unique(age, return_inverse=True)
    radius = np.pi/grid
    remainder = abs(c)*(age*radius)**2/2
    ll, upper = np.empty(grid), np.empty(grid)
    for start in range(0, grid, 128):
        block = slice(start, min(start+128, grid))
        angles = np.arange(block.start, block.stop)*(2*radius)
        z = c*np.exp(-1j*np.outer(angles, ages))[:, index]
        p = base + z.real
        if p.min() <= 0 or p.max() >= 1:
            raise ArithmeticError('requires interior grid probabilities')
        ll[block] = np.log(p).sum(axis=1)
        slope = ((age*z.imag)/p).sum(axis=1)
        upper[block] = ll[block] + abs(slope)*radius + (remainder/p).sum(axis=1)
    return ll, upper


def rank(d):
    """Small singular value of the age-one design for cos and sin."""
    a = d['cross'][d['age'] == 1]
    if len(a) < 2:
        return 0.
    return float(np.linalg.svd(np.column_stack([a.real, a.imag]), compute_uv=False)[-1])


def reflection(d):
    """Age one fixes the possible midpoint of two indistinguishable angles."""
    unit = d['cross'][d['age'] == 1]
    anchor = unit[np.argmax(abs(unit))]
    if abs(anchor) < 1e-6:
        raise ValueError('no sensitive age-one sign')
    lever = abs((d['cross']*np.exp(-1j*d['age']*np.angle(anchor))).imag)
    ages = np.unique(d['age'][lever > 1e-6])
    return dict(ages=ages.tolist(), gcd=int(np.gcd.reduce(ages)),
                min_lever=float(lever[lever > 1e-6].min()))


def fit(d, reference=None, alpha=.05):
    ll, upper = curve(d, GRID)
    k = int(ll.argmax())
    log_ref = logsumexp(ll)-np.log(GRID) if reference is None else score(d, reference)
    keep = upper >= log_ref+np.log(alpha)-1e-8
    # Split the cell about zero into two pieces for a [0, 2 pi] display.
    intervals = []
    selected = np.flatnonzero(np.r_[keep, keep[0]])
    if len(selected):
        for group in np.split(selected, np.flatnonzero(np.diff(selected) != 1)+1):
            intervals.append([float(max(0, group[0]-.5)*DT),
                              float(min(GRID, group[-1]+.5)*DT)])
    return dict(count=len(d), plus=int(d['plus'].sum()), age_one=int(sum(d['age']==1)),
                min_singular=rank(d), theta=k*DT, logp=float(ll[k]), log_ref=float(log_ref),
                reference=reference, alpha=alpha, outer_radians=intervals,
                reference_gain={key:log_ref-score(d, rate) for key, rate in
                                [('zero', 0.), ('nominal', np.pi/6), ('reverse', -np.pi/6)]})


def triggered(d):
    result = d.copy()
    result['age'] = 1
    return result


def compare(a, b):
    # Outer ratio for a single strictly positive, nonwrapping interval each.
    x, y = a['outer_radians'], b['outer_radians']
    if len(x) == len(y) == 1 and min(x[0][0], y[0][0]) > 0:
        return [x[0][0]/y[0][1], x[0][1]/y[0][0]]
    return None


def run():
    book = json.loads((HERE/'manifest.json').read_text())
    keys = [[f'L{l}-{s}' for l, s in BOOKINGS if l == level] for level in (1, 2)]
    data = {k: observations(k, book) for k in sum(keys, [])}
    def group(level, omit=None):
        return np.concatenate([data[k] for k in keys[level-1] if k != omit])
    train = group(1)
    calibration = fit(train)
    frozen = calibration['theta']
    sign_fit = fit(triggered(train))
    held = group(2)
    longest = max(keys[1], key=lambda k: book[k]['writes'])
    def scores(d):
        return dict(n=len(d), gain_zero=score(d, frozen)-score(d, 0.),
                    gain_trigger=score(d, frozen)-score(triggered(d), sign_fit['theta']))
    def site(d, i):
        return d[d['origin'] == i]
    # Address selection uses only trigger paths and amplitudes.
    minimum = np.array([rank(site(held, i)) for i in range(320)])
    sparse = {str(i): reflection(site(held, i)) for i in np.flatnonzero(minimum <= 1e-6)}
    chosen = [0, 319]
    chosen.extend([int(i) for i in np.argsort(-minimum) if i not in chosen][:2])
    parity = [fit(held[held['origin'] % 2 == i], frozen, .025) for i in (0, 1)]
    trial_ll, trial_upper = curve(triggered(held), GRID)
    trigger_all = dict(best_grid=float(trial_ll.argmax()*DT),
                       gain_lower=score(held, frozen)-float(trial_upper.max()))
    return dict(grid=GRID, window=WINDOW, calibration=calibration, trigger_fit=sign_fit,
                trigger_all=trigger_all, sparse=sparse,
                individual={key: dict(active_sha256=book[key]['receipts'][0]['active_sha256'],
                                      **scores(d)) for key, d in data.items()},
                held=fit(held, frozen), held_scores=scores(held),
                omit=longest, shorter=fit(group(2, longest), frozen),
                no_crossing=fit(held[held['stay']], frozen),
                even=parity[0], odd=parity[1], even_over_odd=compare(*parity),
                L2_origins_above_1e_minus_6=int(sum(minimum > 1e-6)),
                chosen=chosen,
                home0_example={k:[[int(a[f]) for f in ('write','end','age','plus')]
                                  for a in site(data[k], 0)] for k in keys[1]},
                origins={str(i):fit(site(held, i), frozen, .05/len(chosen)) for i in chosen})


if __name__ == '__main__':
    (HERE/'clock_fit.json').write_text(json.dumps(run(), indent=2, allow_nan=False)+'\n')
