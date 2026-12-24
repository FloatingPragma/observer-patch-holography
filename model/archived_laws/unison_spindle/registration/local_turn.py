"""What can a waiting charge record if every contact has its own calibration?"""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import clock, trial_booking
from ..paired_signals import standalone
from . import fresh, hold, hold_angle, predict, replay, split, stopped, terminal

KEYS = [f'L2-{seed}' for seed in range(642093, 930093, 1000)]
LEARNED = predict.HERE/'learned.json'
LIMIT = np.log(18/.001)
ROUNDING = 1.e-6
PROBABILITY_ERROR = 1.e-6
FLOOR = 1.e-8


def replay_error(info, tape, mask, held):
    """Cover every trial triple using the independent native hand and link step."""
    # Send the quiet, transfer and total doublet phases around the circle at
    # rates 3, 1, 9. Their probability harmonics map to distinct frequencies.
    t = np.arange(19)*(2*np.pi/19)
    angles = np.column_stack([t, 9*t/4])
    scale = np.where(mask, 1., 3.)
    direct = replay.direct(info, tape, angles, scale=scale, all_signs=True)
    index = np.cumsum(mask).reshape(mask.shape)-1
    if mask.sum() != len(direct):
        raise ValueError('incomplete independent read')
    selected = direct[index[held['write']-1, held['end']]]
    u = t[:, None]
    trial = hold_angle.probability(held, 3*u, 0., u, 9*u).T
    diff = np.fft.fft(selected-trial, axis=1)/len(t)
    err = float(abs(diff).sum(axis=1).max(initial=0.))
    if not err <= PROBABILITY_ERROR:
        raise ArithmeticError('inconsistent detector probabilities')
    return err


def sample(records):
    """Two verified deliveries, one answer per held charge and law."""
    rows, answers, counts = [], [], {}
    worst = 0.
    for key, info, tape, h, alt in records:
        if key in counts:
            raise ValueError('reused settlement')
        data, counts[key] = hold.panel(info, tape)
        held = data[data['idle'] == 1]
        address = held['write']-1, held['end']
        signs = np.stack([h[address], alt[address]])
        if np.any(abs(signs) != 1) or len(set(zip(*address, strict=True))) != len(held):
            raise ValueError('missing or duplicate held sign')
        worst = max(worst, replay_error(info, tape, h[:terminal.WIDTH] != 0, held))
        rows.append(held)
        answers.append(signs > 0)
    totals = {k:sum(r[k] for r in counts.values()) for k in next(iter(counts.values()))}
    if totals['single'] != sum(v for k, v in totals.items() if k != 'single'):
        raise ValueError('incomplete path counts')
    return np.concatenate(rows), np.hstack(answers), totals, worst


def design(data, angle):
    """Plus probabilities are base + real(Z @ [s, h, conjugate(s)*h])."""
    cols = hold_angle.columns(data, angle, 'low')
    return cols[:, 0], cols[:, 1:4]+1j*cols[:, 4:]


def envelope(data, angle):
    """Exact extremes when both unknown phases can change on each sign."""
    a, b, d, e, c = data['terms'].T
    r = np.exp(-1j*angle)
    sides = np.stack([abs(a+d*r), abs(b+e*r), abs(c)])
    total = sides.sum(axis=0)
    return np.maximum(0., 2*sides.max(axis=0)-total)**2, total**2


def moments(group, weight, z):
    """Three complex weighted sums per group."""
    return [np.bincount(group, weight*u.real)+1j*np.bincount(group, weight*u.imag)
            for u in z.T]


def support(coefficients, n):
    """Give a witness and a continuous upper bound. Maximize over h exactly."""
    a, b, c = coefficients
    unit = np.exp(2j*np.pi/n*np.arange(n))
    table = (a[:, None]*unit).real+abs(b[:, None]+c[:, None]*unit.conj())
    best = table.argmax(axis=1)
    s = unit[best]
    h = np.exp(-1j*np.angle(b+c*s.conj()))
    # Keep the maximizing h fixed. At the true s the first derivative vanishes.
    pad = .5*(np.pi/n)**2*(abs(a)+abs(c))
    return np.column_stack([s, h, s.conj()*h]), table[np.arange(len(a)), best]+pad


def interior(p):
    return np.clip(p, FLOOR, 1-FLOOR)


def denominator(p, group, base, z, iterations=96):
    """Choose one reference vector using settings alone. No convergence premise."""
    q = interior(base)
    out = q.copy()
    best = np.full(group.max()+1, -np.inf)
    for _ in range(iterations):
        weight = (p-q)/(q*(1-q))
        witness, bound = support(moments(group, weight, z), 96)
        kl = p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q))
        value = np.bincount(group, kl-weight*(base-q))-bound
        keep = value > best
        best[keep] = value[keep]
        out[keep[group]] = q[keep[group]]

        # Approach the nearest null forecast by a conditional gradient step.
        # Minimize KL along the segment to the witness, separately in each group.
        delta = base+np.einsum('ij,ij->i', z, witness[group]).real-q
        low, high = np.zeros_like(best), np.ones_like(best)
        for _ in range(16):
            mid = (low+high)/2
            trial = interior(q+delta*mid[group])
            gain = np.bincount(group, delta*(p-trial)/(trial*(1-trial)))
            low, high = np.where(gain > 0, mid, low), np.where(gain > 0, high, mid)
        q = interior(q+delta*low[group])
    return out


def penalty(data, angle, q, weight, group):
    """Upper bound on the log mean of the product under the trial angle."""
    if group is None:
        low, high = envelope(data, angle)
        return weight*(np.where(weight > 0, high, low)-q)
    base, z = design(data, angle)
    _, bound = support(moments(group, weight, z), 192)
    return np.bincount(group, weight*(base-q))+bound


def grouping(data, kind):
    if kind == 'individual':
        return None, data['charge']
    cols = {'contact':['end', 'home'], 'home':['end']}[kind]
    names = np.stack([data[k] for k in ['charge', *cols]], axis=1)
    keys, group = np.unique(names, axis=0, return_inverse=True)
    return group.reshape(-1), keys[:, 0]


def charges(sign):
    return np.stack([np.ones(len(sign), bool), sign == -1, sign == 1])


def comparison(data, bits, angles, kind):
    """One fixed product for all quiet angles, including a stopped triplet."""
    if (not len(data) or not np.all(data['idle'] == 1) or not np.isin(data['charge'], [-1, 1]).all()
            or bits.shape != (2, len(data)) or bits.dtype != bool):
        raise ValueError('need matched held signs')
    group, signs = grouping(data, kind)
    p = interior(hold_angle.probability(data, *angles, *angles))
    if group is None:
        q = interior(np.clip(p, *envelope(data, 0.)))
    else:
        q = denominator(p, group, *design(data, 0.))
    weight = (p-q)/(q*(1-q))
    select = charges(data['charge'])
    groups = charges(signs)
    score = np.where(bits, np.log(p/q), np.log((1-p)/(1-q)))@select.T
    score -= PROBABILITY_ERROR*(select@abs(weight))

    def evidence(x):
        return score-groups@penalty(data, x, q, weight, group)-ROUNDING

    stopped, learned = evidence(0.), evidence(angles[0])
    # Each probability has curvature at most 1/2. Bound between endpoints.
    width = .01
    pad = (select@abs(weight))*width**2/16
    radius = np.zeros_like(stopped)
    ends = stopped
    for step in range(1, 315):
        x = step*width
        both = np.minimum(evidence(x), evidence(-x))
        ends = np.minimum(ends, both)
        good = ends-pad > LIMIT
        if not good.any():
            break
        radius[good] = min(x, np.pi)
    # A sign with arbitrary response changes the log-mean bound by at most |weight|.
    result = {}
    for j, name in enumerate(('both', 'vacancy', 'double')):
        costs = np.cumsum(np.sort(abs(weight[select[j]]))[::-1])
        result[name] = dict(n=int(select[j].sum()), groups=int(groups[j].sum()))
        for i, law in enumerate(fresh.ARMS):
            excess = stopped[i, j]-LIMIT
            changed = 0 if excess <= 0 else int(np.searchsorted(costs, excess))+1
            result[name][law] = dict(stop=float(stopped[i, j]), learned=float(learned[i, j]),
                                     radius=float(radius[i, j]), changed=changed)
    return result


def analyse(data, bits, counts, worst, pins):
    fit = json.loads(LEARNED.read_bytes())['spindle']['constant']['angles']
    native = (clock.LOW, clock.LOW*clock.RHO)
    if counts['idle'] != len(data):
        raise ValueError('incomplete sample')
    return dict(kernel=standalone.KERNEL, manifests=pins, calibration=trial_booking.digest(LEARNED),
                settlements=len(KEYS), counts=counts, max_error=worst, limit=float(LIMIT),
                power={name:stopped.power(data, hold_angle.probability(data, *xy, *xy))
                       for name, xy in [('unit', fit), ('spindle', native)]},
                tests={k:comparison(data, bits, fit, k) for k in ('contact', 'home', 'individual')})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.root, args.generate, KEYS)
    else:
        pins = json.loads(Path(__file__).with_suffix('.json').read_bytes())['manifests']
        records = split.deliveries(args.root, keys=KEYS, manifests=pins)
        print(json.dumps(analyse(*sample(records), pins), indent=2, allow_nan=False))
