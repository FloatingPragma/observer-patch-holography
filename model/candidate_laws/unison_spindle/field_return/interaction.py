"""Factorial test of a launch and a later compensating transfer on the same sphere."""

import base64
from collections import Counter
import hashlib
import zlib

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.stats import binomtest

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_loom import balance, later, reader
from ..field_forecast import signs
from ..paired_signals import choice
from ..two_readings import allocation
from . import compare, survey


def event(info, words, bits):
    """The first marked decision on the agreed prefix, independent of meter outcomes."""
    raw = words[:, :27].tobytes()
    prefix = dict(info, records=base64.b64encode(zlib.compress(raw)).decode(),
                  records_sha256=hashlib.sha256(raw).hexdigest())
    _, marks = later.marked(prefix, dict(lo=bits[:27], hi=0))
    return min(((t, e) for t, e, _ in marks if t >= 19), default=None)


def alternatives(info, grid, words, bits, gains, t, e):
    """Order the two paths by B. Keep only a closed two-point orbit."""
    visits, order, index, _, _ = appointments(info)
    paths = []
    for assignment in (1, 0):
        test = bits.copy()
        test[t, e] = assignment
        candidate = words.copy()
        for rev in (False, True):
            stages = sphere._layers(order, visits, rev)
            loads = words[:, t, 0]//27
            for i in (t, t+1):
                current = sphere._pass(loads, stages, test[i, index].astype(np.uint8))
                flags = int((loads == 0).any())+2*int((loads == 2).any())
                if flags != info['stop_flags'][i+1]:
                    return None
                if rev or assignment == bits[t, e]:
                    np.testing.assert_array_equal(current, candidate[:, i])
                candidate[:, i] = current
            if not np.array_equal(loads, words[:, t+1, 2]//3 % 3):
                return None
        if event(info, candidate, test) != (t, e):
            return None
        drive = choice.gains(grid, candidate)
        expected = gains.copy()
        expected[t, e] += assignment-int(bits[t, e])
        expected[t+1, e] -= assignment-int(bits[t, e])
        if not np.array_equal(drive, expected):
            return None
        paths.append(drive[:t+32])
    return paths


def stations(info, e):
    incidence = balance.design(info)[0]
    c = balance.loops(info, incidence).T
    ends = np.nonzero(c.T)[1].reshape(-1, 2)
    relay = ends[e]
    distance = shortest_path(csr_matrix(abs(c@c.T)), indices=relay,
                             unweighted=True).min(axis=0)
    edge = distance[ends].min(axis=1)
    launch = survey.Receiver.select(c, np.flatnonzero(distance >= 3), edge, incidence)
    remote = survey.Receiver.select(c, relay, edge, incidence)
    return launch, remote, np.flatnonzero(edge >= 3)


def returning(p, q, r, s, y, a, b):
    """Canonical forecasts ++, −+, +−, −−. Only the final scores see the actual signs."""
    t = 1  # Row zero holds the last reading before the decision.
    left, right = (p, r) if a > 0 else (q, s)
    back = compare.decision(left[t:], right[t:], y[t:], b, 0)[0]
    actual = left if b > 0 else right
    v = (p[t:]-q[t:]-r[t:]+s[t:])/4
    peak = np.argmax(np.sum(v*v, axis=1))
    w = v-v.mean(axis=0)
    vote = a*b*np.sum(w*(y[t:]-actual[t:]+(a*b)*v))
    early = a*b*(v[peak]@(y[t-1]-actual[t-1]))
    return dict(back=back,
                interaction=int(np.sign(vote)), pre_interaction=int(np.sign(early)))


def observe(info, tape):
    if info['passes'] < 58:
        return 'short'
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3)
    bits = tape['lo'] > tape['hi']
    at = event(info, words, bits)
    if at is None:
        return 'unmarked'
    t, e = at
    gains = allocation.appointments(info, tape, grid)[-1]
    paths = alternatives(info, grid, words, bits, gains, t, e)
    if paths is None:
        return 'open_orbit'
    launch, relay, sources = stations(info, e)
    z, even = signs.first(info, tape)
    options = survey.orientations(z, even, sources)
    if options is None:
        return 'no_launch'
    plus, minus, a = options
    b = 1 if bits[t, e] else -1
    forecasts = [survey.predict(grid, u, f) for f in paths for u in (plus, minus)]
    records = [*forecasts, survey.measured(tape, t+32)]
    front = [relay.read((x[:t], y[:t])) for x, y in records]
    back = [launch.read((x[t-1:], y[t-1:])) for x, y in records]
    result = {}
    for key in ('loop', 'electric'):
        before = [x[key] for x in front]
        values = returning(*(x[key] for x in back), a, b)
        values['out'], values['pre_out'] = compare.decision(
            before[0], before[1], before[-1], a, 0)
        result.update({k+'_'+key: v for k, v in values.items()})
    return (at, result)


def report(rows):
    counts = Counter(row for row in rows if isinstance(row, str))
    valid = [row for row in rows if not isinstance(row, str)]
    tests = {}
    for key in valid[0][1] if valid else ():
        early = key.startswith('pre_')
        bits = [x[key] for _, x in valid]
        n = len(bits)-bits.count(0) if early else len(bits)
        positive = bits.count(1)
        chance = .75 if key.startswith('interaction') else .5
        tail = 'two-sided' if early else 'greater'
        p = binomtest(positive, n, chance, alternative=tail).pvalue if n else None
        tests[key] = dict(n=n, positive=positive, ties=bits.count(0), chance=chance, p=p)
    return dict(omitted=dict(counts), tests=tests,
                events=[row if isinstance(row, str) else list(row[0]) for row in rows])
