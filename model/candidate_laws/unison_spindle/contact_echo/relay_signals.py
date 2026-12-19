"""What reaches the launching home before any of its local words change?"""

import numpy as np
from scipy.stats import binomtest, norm

from ...chime import ports
from ...unison_loom import connection, reader
from ..paired_signals import choice

RISK = .0005
FOLLOW = 24
PREFIX = 12
LAGS = (1, 2, 3, 4)
INSTRUMENTS = ('loop', 'electric')


def extend(grid, words, drive):
    """Keep the two possible prefixes. Use only a mean allocation after release."""
    loads = (words[:, -1, 2]//3 % 3).astype(float)
    forecast = np.zeros((PREFIX-1, len(grid.pair)))
    for row in forecast:
        for edges in grid.visits:
            i, j = grid.pair[edges].T
            row[edges] = .5*(loads[j]-loads[i])
            loads[i] += row[edges]
            loads[j] -= row[edges]
    return np.vstack((drive, forecast))


def forecasts(info, initial, z, assignments, *, direct=False, prefix=False):
    """Fixed order. Launch off, launch on without the return, launch on with it."""
    grid = reader.layout(info)
    corners = info['faces'][z.A]
    edges = np.flatnonzero((grid.pair == z.A).any(axis=1))
    mesh = connection.Mesh(info) if direct else None
    length = z.release+PREFIX if prefix else min(info['passes'], z.back+FOLLOW)
    phase = np.sqrt(connection.S)*initial/2
    table = []
    for case in ((0, 0), (1, 0), (1, 1)):
        words, _ = assignments[case]
        if prefix:
            words = words[:, :z.release+1]
        if direct:
            u = np.expm1(1j*phase)[:, None, None]
            link = np.eye(5)+u*ports.P[grid.port]+u.conj()*ports.Q[grid.port]
            upper = words[grid.pair[:, 1], :, grid.slot[:, 1]].T.astype(int)
            drive = upper//27-upper//3 % 3
        else:
            link = reader.pulses(ports.H[grid.port], phase)
            drive = choice.gains(grid, words)
        if prefix:
            drive = extend(grid, words, drive)
        electric = np.zeros_like(link)
        records = []
        for gain in drive[:length]:
            if direct:
                faces, gradient = mesh.evaluate(link)
                loops = connection.channels(faces)
                link, electric = mesh.step(link, electric, gain, gradient)
            else:
                loops, gradient = reader.loops_and_gradient(grid, link)
                electric += gain[:, None, None]*reader.Y-reader.H*gradient
                link = link@reader.drift(electric)
            records.append(np.r_[loops[corners].ravel(), connection.central(electric)[edges]])
        table.append(records)
    table = np.array(table)
    if not np.array_equal(table[1, :z.release], table[2, :z.release]):
        raise ValueError('reply affects its own past')
    return table, edges


def observed(info, z, tape, edges, length, *, prefix=False):
    """At the two cuts use only the last close so no opening crosses a cut."""
    corners = info['faces'][z.A]
    loops = tape['rate'][:length, corners].reshape(length, 12)
    values = np.column_stack((loops, tape['close'][:length, edges]))
    scale = np.full_like(values, np.sqrt(3.))
    ids = np.arange(length-1)
    cuts = [z.release] if prefix else [z.release, z.local]
    ids = ids[~np.isin(ids+1, cuts)]
    means = (tape['lo'][ids+1]+tape['hi'][ids+1])[:, edges]/2
    values[ids, 12:] = .5*(values[ids, 12:]+means)
    scale[ids, 12:] = np.sqrt(1.5)
    return values, scale


def residual(delta, scale, lag):
    """Project out an offset per meter and any multiple of a delayed template."""
    if not len(delta):
        return delta.copy()

    def centered(v):
        return (v-np.average(v, weights=scale**-2, axis=0))/scale
    r = centered(delta)
    other = np.zeros_like(delta)
    other[lag:] = delta[:-lag]
    q = centered(other)
    norm2 = np.sum(q*q)
    if norm2:
        r -= q*(np.sum(q*r)/norm2)
    return r


def dot(a, b):
    return float(np.sum(a*b))


def scores(table, values, scale, x, y):
    """The measured answer and both comparator labels enter here."""
    blank, off, on = table
    delta = (on-off)/2
    d = delta/scale
    sign = 2*y-1
    baseline = (on+off)/2 if x else blank
    error = sign*(values-baseline)/scale
    power = dot(d, d)
    if power <= 1.e-14:
        return dict(active=x, power=0., signal=0., mixed=0., delay=[[0., 0.] for _ in LAGS])
    signal = dot(d, error)
    # Subtract the additive part of the predicted table. Its signed
    # interaction contrast vanishes for any four assignments.
    mixed = (2*x-1)*(signal-.5*power)
    delay = []
    for lag in LAGS:
        r = residual(delta, scale, lag)
        delay.append([dot(r, r), dot(r, error)])
    return dict(active=x, power=power, signal=signal, mixed=mixed, delay=delay)


def read(info, z, tape, assignments, labels, *, direct=False):
    table, edges = forecasts(info, tape['lo'][0]-tape['hi'][0], z, assignments, direct=direct)
    values, scale = observed(info, z, tape, edges, table.shape[1])
    out = {}
    for meter, col in zip(INSTRUMENTS, (slice(12), slice(12, None)), strict=True):
        for name, end in (('before', z.local), ('full', len(values))):
            take = (slice(z.release, end), col)
            out[meter+'_'+name] = scores(table[(slice(None), *take)], values[take],
                                          scale[take], *labels)
        # Match the most separated report to the last record before release.
        axis = table[2, :, col]-table[1, :, col]
        v = axis[np.argmax((axis**2).sum(axis=1))]
        actual = table[labels[0], z.release-1, col]
        early = (2*labels[1]-1)*dot(v, values[z.release-1, col]-actual) if dot(v, v) > 1.e-14 else 0.
        out[meter+'_early'] = early
    return out


def hidden(info, z, tape, assignments, labels, *, direct=False):
    """After selecting the question, hide every transaction after release."""
    if info['passes'] < z.release+PREFIX:
        return None
    table, edges = forecasts(info, tape['lo'][0]-tape['hi'][0], z, assignments,
                            direct=direct, prefix=True)
    values, scale = observed(info, z, tape, edges, table.shape[1], prefix=True)
    x, y = labels
    result = {}
    for meter, col in zip(INSTRUMENTS, (slice(12), slice(12, None)), strict=True):
        area = (slice(z.release, None), col)
        blank, off, on = table[(slice(None), *area)]
        center = (on+off)/2 if x else blank
        d = (on-off)/scale[area]/2
        error = (values[area]-center)/scale[area]
        result[meter] = (2*y-1)*dot(d, error) if dot(d, d) > 1.e-14 else 0.
    return x, result


def votes(a, *, chance=.5, control=False):
    v = np.asarray(a)
    k = int((v > 0).sum())
    n = int((v != 0).sum()) if control else len(v)
    tail = 'two-sided' if control else 'greater'
    p = binomtest(k, n, chance, alternative=tail).pvalue if n else None
    return dict(n=len(v), wins=k, ties=int((v == 0).sum()), p=p)


def strength(rows):
    if not rows:
        return None
    p, score = np.sum(rows, axis=0)
    if p < 1.e-14:
        return None
    s = norm.isf(RISK/2)*np.sqrt(p)
    return dict(norm=float(np.sqrt(p)), estimate=float(score/p),
                interval=[float((score-s)/p), float((score+s)/p)])


def capped(block):
    """Keep the magnitude of a weak interaction under the same four-way null."""
    logs = []
    for row in block:
        magnitude = np.sqrt(row['power'])
        stake = .25/max(1., magnitude)
        logs.append(np.log1p(np.clip(stake*row['mixed'], -.99, .33)))
    positive = sorted((x for x in logs if x > 0), reverse=True)
    remaining = sum(logs)-np.r_[0., np.cumsum(positive)]
    return dict(log_e=float(sum(logs)),
                exceptions=int(np.sum(remaining > np.log(1/RISK)+1.e-6)))


def summarize(block):
    on = [r for r in block if r['active']]
    off = [r for r in block if not r['active']]
    return dict(active=votes([r['signal'] for r in on]),
                blank=votes([r['signal'] for r in off], control=True),
                interaction=votes([r['mixed'] for r in block], chance=.75),
                additive_null=capped(block),
                active_gain=strength([(r['power'], r['signal']) for r in on]),
                blank_gain=strength([(r['power'], r['signal']) for r in off]),
                interaction_gain=strength([(.25*r['power'], .5*r['mixed']) for r in block]),
                against_delay={str(lag):strength([r['delay'][j] for r in on])
                               for j, lag in enumerate(LAGS)})


def report(blocks):
    return {k:(votes([b[k] for b in blocks], control=True) if k.endswith('_early')
               else summarize([b[k] for b in blocks])) for k in blocks[0]} if blocks else {}
