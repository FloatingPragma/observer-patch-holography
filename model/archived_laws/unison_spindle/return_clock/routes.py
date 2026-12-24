"""Follow the load and operator from the last station, using delivered records."""
from typing import NamedTuple

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader

PREFIX = 36


class Step(NamedTuple):
    home: int
    crossings: int
    read: bool
    operator: np.ndarray
    bare: np.ndarray


class Trip(NamedTuple):
    start: int
    origin: int
    end: int
    charge: int
    tied: bool
    steps: list[Step]

    @property
    def returned(self):
        return self.origin == self.steps[-1].home


def trace(mesh, code, pulses, link):
    """For each endpoint, give its source, contacts and two candidate transports."""
    src = np.arange(mesh.n)
    hits = np.zeros(mesh.n, int)
    tied = np.zeros(mesh.n, bool)
    full = np.tile(np.eye(5, dtype=complex), (mesh.n, 1, 1))
    bare = full.copy()
    for edges in mesh.visits:
        a, b = mesh.pair[edges].T
        f = code[a, mesh.slot[edges, 0]]
        x, y = f//27, f//9 % 3
        meeting = (x == y) & (x != 1)
        tied[src[a[meeting]]] = tied[src[b[meeting]]] = True
        for op in (full, bare):
            op[a] = pulses[edges] @ op[a]
            op[b] = reader.adjoint(pulses[edges]) @ op[b]
        moved = edges[(abs(x-y) == 1) & (f//3 % 3 != x)]
        i, j = mesh.pair[moved].T
        hits[src[i]] += 1
        hits[src[j]] += 1
        src[i], src[j] = src[j], src[i]
        full[i], full[j] = reader.adjoint(link[moved]) @ full[j], link[moved] @ full[i]
        bare[i], bare[j] = bare[j], bare[i]
    if np.max(abs(reader.adjoint(full) @ full-np.eye(5))) > 1.e-9:
        raise ArithmeticError('unstable link reconstruction')
    return src, hits[src], tied[src], full, bare


def plan(info, tape):
    """No signs enter. Write indices run from 1 through the prefix."""
    m = reader.layout(info)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int).transpose(1, 0, 2)
    station = np.asarray(info['ballots']) % 2 == 0
    mask = (words//27 != words//3 % 3).any(axis=2)
    field = reader.replay(info, tape, mask, stop=PREFIX, report=True)
    records, trips = [], []
    for t, link in enumerate(field['U']):
        z = (tape['lo'][t]-tape['hi'][t])/np.sqrt(12)
        pulses = reader.pulses(ports.H[m.port], z)
        entry = trace(m, words[t], pulses, link)
        records.append(entry)
        src, hits = entry[:2]
        before = words[t, src, 0]//27-1
        after = words[t, :, 2]//3 % 3-1
        if np.any((before != after) & (after != 0)) or np.any((hits > 0) & ~mask[t]):
            raise ValueError('charge or read mask disagrees with decoded contacts')
        for endpoint in np.flatnonzero(station & mask[t] & (after != 0)):
            h, k, tied, steps = endpoint, t, False, []
            while True:
                source, moves, meeting, full, bare = records[k]
                tied |= bool(meeting[h])
                steps.append(Step(int(h), int(moves[h]), bool(mask[k, h]),
                                  full[h].copy(), bare[h].copy()))
                h = source[h]
                if k == 0 or (station[h] and mask[k-1, h]):
                    break
                k -= 1
            if words[k, h, 0]//27-1 != after[endpoint]:
                raise ValueError('lost the incoming unit')
            trips.append(Trip(k, int(h), t+1, int(after[endpoint]), tied, steps[::-1]))
    return trips
