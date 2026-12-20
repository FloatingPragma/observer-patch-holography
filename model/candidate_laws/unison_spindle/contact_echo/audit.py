"""Reconstruct selected comparisons from changed fluxes in latest service order."""

import numpy as np

from ...chime import memory
from ...unison_loom import reader


def verify(info, tape, words, trip, contact, readings):
    mesh = reader.layout(info)
    begin, end = trip.begin, trip.matched
    winner = tape['lo'] > tape['hi']
    winner[begin, contact] = ~winner[begin, contact]
    actual = words[:, :, 2].astype(int)//3 % 3
    counter = actual.copy()
    loads = actual[:, begin-1].copy() if begin else np.array(info['initial_loads'])
    live = direction = None
    path = []
    for t in range(begin, end+1):
        for edges in mesh.visits:
            i, j = mesh.pair[edges].T
            total = loads[i]+loads[j]
            lower = total//2+(total % 2)*winner[t, edges]
            seen = words[i, t, mesh.slot[edges, 0]].astype(int)
            flux = lower-loads[i]-(seen//3 % 3-seen//27)
            for x in np.flatnonzero(flux):
                left, right = int(i[x]), int(j[x])
                if t == begin and edges[x] == contact:
                    live = trip.A
                    direction = int(flux[x] if left == live else -flux[x])
                elif live in (left, right):
                    dest = right if live == left else left
                    if int(flux[x] if dest == left else -flux[x]) != direction:
                        raise ValueError('unexpected signed flux')
                    path.append((t, live, dest))
                    live = None if dest == trip.A else dest
            loads[i], loads[j] = lower, total-lower
        if int((loads == 0).any())+2*int((loads == 2).any()) != info['stop_flags'][t+1]:
            raise ValueError('changed termination record')
        counter[:, t] = loads
    if tuple(path) != trip.path or direction not in (-1, 1):
        raise ValueError('changed route')
    np.testing.assert_array_equal(counter[:, end], actual[:, end])
    index = memory.chart(info)[2]
    error = 0.
    for name, site, first in (('A', trip.A, trip.back), ('B', trip.B, trip.receive)):
        edges = index[site]
        sense = np.where(mesh.pair[edges, 0] == site, 1, -1)
        n = readings[name]['n']
        expected = np.r_[0, np.full(n, direction), 0]
        np.testing.assert_array_equal((counter-actual)[site, first-1:first+n+1], expected)
        scores = []
        for t in range(first-1, first+n):
            raw = (.5*(tape['close'][t, edges]@sense)
                   +.25*((tape['lo'][t+1, edges]+tape['hi'][t+1, edges])@sense))
            d = raw+info['initial_loads'][site]-.5*(counter[site, t]+actual[site, t])
            scores.append(-direction*d)
        for k, v in zip(('early', 'first', 'score'), (scores[0], scores[1], sum(scores[1:]))):
            error = max(error, abs(v-readings[name][k]))
    if not error < 1.e-11:
        raise ArithmeticError('different electric comparison')
    return float(error)
