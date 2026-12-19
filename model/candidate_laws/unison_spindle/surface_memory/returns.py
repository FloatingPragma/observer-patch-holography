"""Forecast ring readings outside the sending homes with a cut at load return."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.stats import binom

from ...chime import sphere
from ...unison_loom import balance, connection, later, reader
from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, split
from . import mirror, reflections

KEYS = [f'L2-{seed}' for seed in range(1634093, 1762093, 1000)]
RECEIPT = Path(__file__).with_name('return.json')
TIMES = range(1, 44, 6)
LAGS = 5
TESTS = ('outside', 'immediate', 'distant')


@dataclass(frozen=True)
class Group:
    seams: np.ndarray
    bits: np.ndarray

    def alternatives(self, pair, lags=LAGS):
        """Return the two drives in first-bit order. No later transfer enters."""
        if len(pair) != 2:
            raise ValueError('need launch and return only')
        window = np.pad(pair, ((0, lags-2), (0, 0)))
        reverse = window.copy()
        reverse[:2, self.seams] += np.array([1, -1])[:, None]*(1-2*self.bits)
        return np.stack((reverse, window) if self.bits[0] else (window, reverse))


def select(info, tape, grid, words, times=TIMES):
    groups = {t:[] for t in times if t+1 < words.shape[1]}
    for t, e, bit, compensated in later.splits(info, tape):
        if t > times[-1]:
            break
        if t in groups and compensated:
            groups[t].append((e, bit))
    result = {}
    for t, events in groups.items():
        if not events:
            result[t] = 'empty'
            continue
        ids, bits = np.array(events).T
        after = (words[:, t, 2]//3 % 3).astype(int)
        after[grid.pair[ids]] += (1-2*bits[:, None])*np.array([1, -1])
        result[t] = Group(ids, bits) if (after == 0).any() and (after == 2).any() else 'stop'
    return result


def audit(info, tape, grid, words, groups):
    """Reverse every retained group. Disjoint blocks rejoin before the next change."""
    changes = [(t, g.seams) for t, g in groups.items() if isinstance(g, Group)]
    other, comparisons, changed = reflections.reverse(info, tape, grid, words, changes)
    alt = select(other, comparisons, grid, changed)
    if alt.keys() != groups.keys():
        raise ValueError('different openings')
    for t, group in groups.items():
        if isinstance(group, str):
            if alt[t] != group:
                raise ValueError('different exclusion')
        else:
            np.testing.assert_array_equal(alt[t].seams, group.seams)
            np.testing.assert_array_equal(alt[t].bits, 1-group.bits)


@dataclass(frozen=True)
class Chart:
    faces: np.ndarray
    incidence: np.ndarray
    distance: np.ndarray

    def regions(self, grid, ids):
        senders = grid.pair[ids].ravel()
        outside = np.ones(len(self.distance), bool)
        outside[self.faces[senders].ravel()] = False
        incident = self.incidence[ids].any(axis=0)
        distant = self.distance[incident].min(axis=0) >= 2
        if np.any(distant & ~outside):
            raise ValueError('distant ring touches a sender')
        return outside, distant


def chart(info):
    c = abs(balance.loops(info, balance.design(info)[0]))
    path = shortest_path(c.T@c > 0, directed=False, unweighted=True)
    return Chart(np.array(info['faces']), c, path)


def grade(predicted, measured, outside, distant):
    """A positive score favours bit one. A zero score always predicts bit zero."""
    a, b = predicted[:, 1:len(measured)+1]
    advantage = ((b-a)*(measured-(a+b)/2)).sum(axis=-1)
    scores = [advantage[:, outside].sum(), advantage[0, outside].sum(),
              advantage[:, distant].sum()]
    if not np.all(np.isfinite(scores)):
        raise ArithmeticError('nonfinite comparison')
    return np.sign(scores).astype(int).tolist()


def record(info, tape, geometry):
    np.testing.assert_array_equal(info['faces'], geometry.faces)
    grid = reader.layout(info)
    mesh = connection.Mesh(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    groups = select(info, tape, grid, words)
    audit(info, tape, grid, words, groups)
    initial = tape['lo'][0]-tape['hi'][0] if info['passes'] else None
    ledger = mirror.gains(grid, words)
    rows = []
    for t, group in groups.items():
        if isinstance(group, str):
            rows.append(group)
            continue
        choices = group.alternatives(ledger[t:t+2])
        predicted = mirror.field_means(grid, mesh, initial, ledger[:t], choices)[0]
        outside, distant = geometry.regions(grid, group.seams)
        measured = tape['rate'][t+2:t+LAGS+1]
        decisions = grade(predicted, measured, outside, distant) if len(measured) else []
        rows.append([group.seams.tolist(), group.bits.tolist(), decisions])
    return dict(reports=info['passes'], groups=rows)


def summarize(records):
    counts = np.zeros((len(TIMES), len(TESTS), 3), int)
    first = np.zeros((len(TESTS), 2), int)
    exclusions = dict(empty=0, stop=0, no_answer=0, incomplete=0, missing=0)
    for record in records.values():
        exclusions['missing'] += len(TIMES)-len(record['groups'])
        seen = False
        for i, row in enumerate(record['groups']):
            if isinstance(row, str):
                exclusions[row] += 1
                continue
            _, bits, choices = row
            if not choices:
                exclusions['no_answer'] += 1
                continue
            if record['reports'] <= TIMES[i]+LAGS:
                exclusions['incomplete'] += 1
            for j, choice in enumerate(choices):
                correct = int((choice > 0) == bits[0])
                counts[i, j] += [correct, 1, int(choice == 0)]
                if not seen:
                    first[j] += [correct, 1]
            seen = True
    tests = {}
    for j, name in enumerate(TESTS):
        yes, n, ties = map(int, counts[:, j].sum(axis=0))
        tests[name] = dict(correct=yes, decisions=n, ties=ties,
                           tail=float(binom.sf(yes-1, n, .5)),
                           first=first[j].tolist(), by_report=counts[:, j].tolist())
    return dict(exclusions=exclusions, tests=tests)


def run(root, pins):
    records = {}
    for key, info, tape, _, _ in split.deliveries(root, keys=KEYS, manifests=pins):
        if not records:
            geometry = chart(info)
        records[key] = record(info, tape, geometry)
    return dict(kernel=KERNEL, manifests=pins, results=summarize(records), records=records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--register', action='store_true')
    args = parser.parse_args()
    if args.generate:
        fresh.generate(args.root, args.generate, KEYS)
    if args.register:
        pins = {a:booking.digest(args.root/a/'manifest.json') for a in fresh.ARMS}
    else:
        pins = json.loads(RECEIPT.read_bytes())['manifests']
    results = run(args.root, pins)
    if args.register:
        reflections.save(RECEIPT, results)
    elif json.loads(RECEIPT.read_bytes())['records'] != results['records']:
        raise ValueError('different decisions')
    print(results['results'])
