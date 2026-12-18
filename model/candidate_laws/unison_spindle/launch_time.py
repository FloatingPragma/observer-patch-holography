"""Time the interaction using only single-crossing signs after decoding by loops."""
import json
from math import log

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import connection, reader
from . import clock, launch, launch_signal
from .clock import HERE

OMEGA = -clock.LOW*np.array([0., 1., clock.RHO])
AXES = np.zeros((3, 5, 5))
AXES[0, :3, :3] = clock.AXIS
AXES[1, :3, :3] = np.eye(3)-clock.AXIS
AXES[2, 3:, 3:] = np.eye(2)
ROW = [('write', int), ('start', int), ('end', int), ('age', int), ('edge', int),
       ('frequency', float, (2, 5)), ('coefficient', complex, (2, 5, 3))]


def crossing(info, contrasts, home_depth):
    """Keep exactly one swap, possibly preceded by silent home writes."""
    m = reader.layout(info)
    mesh = connection.Mesh(info)
    n, t = m.n, min(info['passes'], 24)
    words = sphere._codes(info).reshape(n, -1, 3).astype(int)
    i, j = m.pair.T
    ask = launch_signal.mask(info)
    a, b = m.slot.T
    # Index the two ends in both directions. Each slot touches one home.
    home = np.arange(n)
    turns = np.empty((n, 3, 5, 5), complex)
    state = np.tile(reader.RESET, (n, 1))
    age = np.zeros(n, int)
    rows = []
    for k in range(t-1):
        age += 1
        pulse = reader.pulses(ports.H[m.port], contrasts[k]/np.sqrt(12))
        if k == 0:
            link = pulse.copy()
            electric = np.zeros_like(link)
        code = words[i, k, a]
        gain = code//3 % 3 - code//27
        swap = (gain != 0) & ((code//27+code//9 % 3) % 2 == 1)
        turns[i, a] = pulse
        turns[j, b] = reader.adjoint(pulse)
        moving = np.zeros((n, 3), bool)
        moving[i, a] = moving[j, b] = swap
        if (moving.any(axis=1) & ~ask[k]).any():
            raise ValueError('hand travelled without reset')
        following, new = mesh.step(link, electric, gain)
        # Prefix columns leave the last clock duration as a free parameter.
        before = np.einsum('kij,nj->nik', AXES, state)
        prefix = []
        for slot in range(3):
            before = turns[:, slot] @ before
            prefix.append(before)
        if k > 0:
            prefix = np.stack(prefix, axis=1)
            side = np.tile(reader.RESET, (n, 1))
            side[home % 2 == 1, 3] *= -1j
            suffix = [side]
            for slot in (2, 1):
                side = np.einsum('ni,nij->nj', side, turns[:, slot])
                suffix.append(side)
            suffix = np.stack(suffix[::-1], axis=1)
            first, last = moving.argmax(axis=1), 2-moving[:, ::-1].argmax(axis=1)
            for forward in (True, False):
                x, y, p, q = (i, j, a, b) if forward else (j, i, b, a)
                keep = (swap & (first[x] == p) & (last[y] == q)
                        & (home_depth[x] >= 2) & (home_depth[y] >= 2))
                edges = np.flatnonzero(keep)
                source, dest = x[edges], y[edges]
                row = np.zeros(len(edges), ROW)
                row['write'], row['start'], row['end'] = k+1, source, dest
                row['edge'], row['age'] = edges, age[source]
                left = suffix[dest, q[edges], None, :]
                right = prefix[source, p[edges]]
                if forward:
                    left = left @ link[edges]
                else:
                    right = reader.adjoint(link[edges]) @ right
                for branch, E in enumerate((electric, new)):
                    w, V = np.linalg.eigh(-1j*E[edges])
                    row['frequency'][:, branch] = (1 if forward else -1)*reader.H*w
                    row['coefficient'][:, branch] = ((left @ V).swapaxes(1, 2)
                                                     * (reader.adjoint(V) @ right))
                rows.append(row)
        # All hands which interacted by swap are reset. Only stationary
        # hands need their nominal waveform carried into the next write.
        state = before @ np.exp(1j*OMEGA)
        state[ask[k]] = reader.RESET
        age[ask[k]] = 0
        link, electric = following, new
    return np.concatenate(rows)


def likelihood_data(rows, signs, side):
    w = rows['frequency'][:, side]
    midpoint = (w.max(axis=1)+w.min(axis=1))/2
    return (rows['coefficient'][:, side], w-midpoint[:, None], signs)


def value(data, delay, duration, radius=0.):
    coeff, w, signs = data
    phase = np.exp(1j*OMEGA*duration)
    drift = np.exp(1j*delay*w)
    parts = np.einsum('ijk,k->ij', coeff, phase)
    amp = (drift*parts).sum(axis=1)
    prob = np.abs(amp)**2
    p = np.where(signs > 0, prob, 1-prob)
    if np.min(p) <= 0:
        return -np.inf, np.inf
    score = float(np.log(p).sum())
    if radius == 0:
        return score, score
    # Remove an immaterial global phase from each generator. The norm
    # of the first derivative on a centre-to-point segment is at most r,
    # and that of the second derivative is at most r squared.
    drift_deriv = 1j*(drift*parts*w).sum(axis=1)
    tick_deriv = 1j*np.einsum('ij,ijk,k->i', drift, coeff, phase*(OMEGA-OMEGA.min()/2))
    weight = 2*amp.conj()*signs/p
    r = radius*(abs(w).max(axis=1)-OMEGA.min()/2)
    upper = score + radius*(abs((weight*drift_deriv).real.sum())+
                            abs((weight*tick_deriv).real.sum())) + (2*r*r/p).sum()
    return score, float(upper)


def profile(rows, signs, depth=7):
    """Outer cover on [-1,1] × [0,2]. Never straddle the drift knot."""
    both = [likelihood_data(rows, signs, k) for k in (0, 1)]
    ref = value(both[1], 0., 1.)[0]
    cut = ref-log(20)
    controls = {name: ref-value(both[int(x >= 0)], x, y)[0]
                for name, x, y in [('early', -1., 1.), ('late', 1., 1.),
                                   ('stopped', 0., 0.), ('twice', 0., 2.)]}
    todo = [(x, y, .5, 0) for x in (-.5, .5) for y in (.5, 1.5)]
    inside, outside = [], []
    visits = 0
    while todo:
        x, y, r, level = todo.pop()
        score, upper = value(both[int(x > 0)], x, y, r)
        visits += 1
        if upper < cut-1.e-7:
            continue
        if score >= cut:
            inside.append([x, y, score-ref])
        if level == depth:
            outside.append([x, y])
        else:
            todo.extend((x+i, y+j, r/2, level+1)
                        for i in (-r/2, r/2) for j in (-r/2, r/2))
    half = .5/2**depth
    return dict(count=len(rows), prior_wait=int(np.sum(rows['age'] > 1)), controls=controls,
                nominal=ref, boxes=len(outside), evaluated=visits, half=half,
                lower=(np.min(outside, axis=0)-half).tolist(),
                upper=(np.max(outside, axis=0)+half).tolist(),
                best_centre=max(inside, key=lambda row: row[2]))


def trial(info, tape, signs, choice):
    """The remote loops choose the branch without looking at hand answers."""
    diff = tape['lo'][:clock.STOP]-tape['hi'][:clock.STOP]
    forecast = launch_signal.predict(info, diff, choice)
    d = forecast['d'] >= 2
    t = len(forecast['ask'])
    gain = launch_signal.normal(tape['rate'][:t, d], forecast['loop'][:, :, d], 0)['gain']
    best = int(gain < 0)
    alt = []
    for which in (best, 1-best):
        contrasts = diff.copy()
        contrasts[0, choice['edges']] = choice['alternatives'][which]*np.sqrt(12)
        rows = crossing(info, contrasts, forecast['h'])
        times = rows['write']-1, rows['end']
        seen = signs[times]
        if (not np.all(abs(seen) == 1) or len(np.unique(np.column_stack(times), axis=0)) != len(rows)):
            raise ValueError('missing or duplicated hand answer')
        score = value(likelihood_data(rows, seen, 1), 0., 1.)[0]
        nominal = forecast['plus'][which][times]
        if abs(score-np.log(np.where(seen > 0, nominal, 1-nominal)).sum()) > 1.e-5:
            raise ArithmeticError('clock methods disagree')
        alt.append((rows, seen, score))
    rows, seen, score = alt[0]
    note = dict(inferred=best, launch_gain=score-alt[1][2], count=len(rows),
                example={k: int(rows[0][k]) for k in ('write', 'start', 'end', 'age', 'edge')})
    return rows, seen, note


def report():
    trials = {key: trial(info, tape, signs, choice)
              for key, info, tape, signs, _, choice in launch.design()}
    rows, signs, notes = zip(*trials.values(), strict=True)
    return dict(histories=dict(zip(trials, notes, strict=True)),
                other_branch=sum(v['launch_gain'] for v in notes),
                cover=profile(np.concatenate(rows), np.concatenate(signs)))


if __name__ == '__main__':
    out = report()
    (HERE/'launch_time.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(out['cover'], out['other_branch'])
