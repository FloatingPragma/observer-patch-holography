"""Identify ordered reset and read events from the local contact records."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order

from ...chime import sphere
from ...unison_loom import reader
from .. import clock, clock_trial
from ..contact_echo import crossed, timing
from ..registration import replay, terminal

PAIRS = (('A22', 'B37'), ('B37', 'A41'), ('A27', 'B35'), ('B35', 'A38'),
         ('A22', 'A27'), ('B35', 'B37'), ('A38', 'A41'))
ARMS = crossed.ARMS
TOL = 1.e-8


def angle(p):
    return np.arcsin(np.sqrt(np.clip(p, 0., 1.)))


def histories(grid, length):
    """One event per shared contact, one private close per home and report."""
    count = len(grid.pair)
    slots = np.full((grid.n, 3), -1)
    slots[grid.pair, grid.slot] = np.arange(count)[:, None]
    if slots.min() < 0:
        raise ValueError('incomplete appointment order')
    offsets = (grid.n+count)*np.arange(length)
    visits = slots[None]+offsets[:, None, None]
    closes = count+np.arange(grid.n)[None]+offsets[:, None]
    events = np.concatenate((visits, closes[:, :, None]), axis=2)
    rows = events.transpose(1, 0, 2).reshape(grid.n, -1)
    src, dst = rows[:, :-1].ravel(), rows[:, 1:].ravel()
    graph = csr_matrix((np.ones(len(src)), (src, dst)), shape=((grid.n+count)*length,)*2)
    # Check the two addresses of every marker. Their relative order is a
    # property of the local records, independent of global service order.
    markers = {}
    for letter, a, peer, slot, reports in [
            ('A', 7, 6, 0, crossed.START+crossed.END),
            ('B', 78, 66, 2, crossed.RELAY)]:
        for t in reports:
            if visits[t, a, slot] != visits[t, peer, slot]:
                raise ValueError('unmatched marker')
            markers[f'{letter}{t}'] = int(visits[t, a, slot])
    return graph, closes, markers


def reachable(graph, source):
    mask = np.zeros(graph.shape[0], bool)
    mask[breadth_first_order(graph, source, return_predecessors=False)] = True
    return mask


@dataclass
class Panel:
    data: np.ndarray
    origins: np.ndarray
    mask: np.ndarray
    probability: np.ndarray
    discrepancy: float
    graph: csr_matrix
    markers: dict
    begin: np.ndarray
    finish: np.ndarray

    def labels(self, i):
        row = self.data[i]
        t = row['write']-1
        return [int(self.origins[i]), int(t-row['age']), int(row['receiver']), int(t)]

    def eligible(self, a, b):
        x, y = self.markers[a], self.markers[b]
        after = reachable(self.graph, x)
        before = reachable(self.graph.T, y)
        if not after[y] or before[x] != after[y]:
            raise ValueError('unordered endpoints')
        return np.flatnonzero((self.begin >= 0) & after[self.begin] & before[self.finish])

    def chain(self, ids, weight):
        """Longest path in the order of whole hand intervals, allowing touching."""
        previous = {}
        for j in ids:
            before = reachable(self.graph.T, self.begin[j])
            if not before[self.begin[j]] or before[self.finish[j]]:
                raise ValueError('invalid reset order')
            prior = max([(0., ())]+[v for k, v in previous.items() if before[self.finish[k]]])
            previous[j] = (float(prior[0]+weight[j]), prior[1]+(int(j),))
        return max([(0., ())]+list(previous.values()))


def prepare(info, tape):
    """Build the design before reading any sign values."""
    end = terminal.WIDTH
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)[:, :end]
    fired = (words//27 != words//3 % 3).any(axis=2).T
    view = dict(info, passes=end)
    data = clock.design(view, tape['lo'][:end]-tape['hi'][:end], fired.astype(int))
    origins, _ = clock_trial.routes(view, grid, data, fired)
    angles = np.vstack(([0., 0.], timing.NATIVE))
    prob = np.column_stack([abs(clock.amplitude(data, *a))**2 for a in angles])
    direct = replay.direct(view, tape, angles, all_signs=True)
    error = float(abs(direct-prob).max())
    if not error <= TOL:
        raise ArithmeticError('inconsistent clock forecasts')
    graph, closes, markers = histories(grid, end)
    reset = data['write']-1-data['age']
    valid = reset >= 0
    if not fired[reset[valid], origins[valid]].all():
        raise ValueError('absent previous read')
    begin = np.where(valid, closes[reset, origins], -1)
    finish = closes[data['write']-1, data['receiver']]
    return Panel(data, origins, fired, prob, error, graph, markers, begin, finish)


def choose(panel):
    result = {}
    for pair in PAIRS:
        ids = panel.eligible(*pair)
        row = dict(eligible=len(ids))
        for j, arm in enumerate(ARMS, 1):
            weights = abs(angle(panel.probability[:, j])-angle(panel.probability[:, 0]))
            score, path = panel.chain(ids, weights)
            row[arm] = dict(predicted=score, ids=list(path))
        result['-'.join(pair)] = row
    return result
