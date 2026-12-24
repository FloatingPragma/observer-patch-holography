"""One receiver's own detector answers against three jointly concealed preparations."""
from itertools import product
import json

import numpy as np
from scipy.special import logsumexp

from ..chime import ports, sphere
from ..unison_loom import connection, reader
from . import launch
from .clock import HERE

WORDS = np.array(list(product(range(2), repeat=3)))


def select(info, home, pack):
    mesh = reader.layout(info)
    options = []
    for choice in pack:
        distance = launch.depth(mesh, choice)[1][info['faces'][home]].min()
        if distance >= 2:
            options.append((choice, int(distance)))
    ordered = sorted(options, key=lambda v: -v[0]['score']/v[1]**2)
    if len(ordered) < 3:
        raise ValueError('too few remote triples')
    return ordered[:3]


def layout(info, home):
    mesh = reader.layout(info)
    contacts = np.flatnonzero((mesh.pair == home).any(axis=1))
    corners = np.array(info['faces'][home])
    if len(contacts) != 3 or len(corners) != 3:
        raise ValueError('not a complete home')
    return contacts, corners


def prediction(info, home, choices, public):
    m = reader.layout(info)
    contacts, corners = layout(info, home)
    t = min(info['passes'], 24)
    code = sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], :t, m.slot[:, 0]].astype(int).T
    flux = code//3 % 3 - code//27
    means = []
    prior = np.ones(len(WORDS))
    opening = np.tile(public, (len(WORDS), 1))
    for j, (v, _) in enumerate(choices):
        if not np.isnan(opening[:, v['edges']]).all():
            raise ValueError('launch settings must be erased and disjoint')
        opening[:, v['edges']] = v['alternatives'][WORDS[:, j]]
        prior *= v['prior'][WORDS[:, j]]
    if not np.isfinite(opening).all() or abs(prior.sum()-1) > 1.e-12:
        raise ValueError('incomplete public data')
    for trial in opening:
        link = reader.pulses(ports.H[m.port], trial)
        field = np.zeros_like(link)
        local = []
        for k in range(t):
            rate, force = reader.loops_and_gradient(m, link)
            field += flux[k, :, None, None]*reader.Y-reader.H*force
            local.append(np.r_[rate[corners].ravel(), connection.central(field[contacts])])
            link = link @ reader.drift(field)
        means.append(local)
    mu = np.stack(means)
    for j, (_, distance) in enumerate(choices):
        pairs = [np.flatnonzero(WORDS[:, j] == bit) for bit in (0, 1)]
        if not np.array_equal(mu[pairs[0], :distance], mu[pairs[1], :distance]):
            raise ValueError('nonlocal dependence before first possible response')
    return mu, prior


def score(y, mu, prior, actual):
    log_like = -np.cumsum(np.sum((mu-y)**2, axis=2), axis=1)/6
    log_joint = log_like+np.log(prior)[:, None]
    log_mixture = logsumexp(log_joint, axis=0)
    gain = log_like[actual]-log_mixture
    posterior = np.exp(log_joint[:, -1]-log_mixture[-1])
    return dict(count=int(y.size), gain=float(gain[-1]), trace=gain.tolist(),
                map_word=int(np.argmax(posterior)), likelihood_word=int(np.argmax(log_like[:, -1])),
                posterior=posterior.tolist(), chi2=float(-2*log_like[actual, -1]))


def local(info, home, pack, tape):
    opening = tape['lo'][0]-tape['hi'][0]
    choices = select(info, home, pack)
    public = opening/np.sqrt(12)
    for v, _ in choices:
        public[v['edges']] = np.nan
    mu, prior = prediction(info, home, choices, public)
    contacts, corners = layout(info, home)
    y = np.column_stack((tape['rate'][:24, corners].reshape(mu.shape[1], 12),
                         tape['close'][:24, contacts]))
    truth = np.array([launch.identify(v, opening) for v, _ in choices])
    actual = int(np.flatnonzero((WORDS == truth).all(axis=1)).item())
    panels = {k: score(y[:, ids], mu[:, :, ids], prior, actual)
              for k, ids in [('joint', slice(None)), ('loops', slice(12)), ('closing', slice(12, None))]}
    return dict(home=home, corners=corners.tolist(), contacts=contacts.tolist(),
                sources=[v['corner'] for v, _ in choices], distances=[d for _, d in choices],
                actual=actual, prior=prior.tolist(), **panels)


def pool(rows):
    out = {}
    for name in ('joint', 'loops', 'closing'):
        trace = [r[name]['trace'] for r in rows]
        gain = np.sum([np.pad(x, (0, 24-len(x)), mode='edge') for x in trace], axis=0)
        out[name] = dict(gain=float(gain[-1]), ratio=float(np.exp(gain[-1])), trace=gain.tolist(),
                         count=sum(r[name]['count'] for r in rows),
                         correct=sum(r[name]['map_word'] == r['actual'] for r in rows),
                         chi2=sum(r[name]['chi2'] for r in rows))
    return out


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    histories = {}
    for key, expected in book.items():
        info, tape, _, pack = launch.sample(key, expected)
        histories[key] = [local(info, home, pack, tape) for home in (0, len(info['faces'])-1)]
    return dict(histories=histories, primary=pool([v[0] for v in histories.values()]),
                partner=pool([v[1] for v in histories.values()]))


if __name__ == '__main__':
    result = report()
    (HERE/'launch_origin.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for name in ('primary', 'partner'):
        for panel, row in result[name].items():
            print(name, panel, row['count'], row['ratio'], row['correct'])
