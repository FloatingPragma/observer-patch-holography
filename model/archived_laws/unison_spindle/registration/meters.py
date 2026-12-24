"""Local charge and circulation comparisons. Each send has its own 48 reports."""
from dataclasses import dataclass
import json

import numpy as np
from scipy.linalg import solve_triangular
from scipy.sparse.csgraph import shortest_path

from ...unison_loom import balance, reader
from .. import clock_trial as trial, trial_booking as booking
from ..paired_signals import choice, read

LAGS = np.arange(-6, 7)
LENGTH = choice.LONG
CORE = np.arange(7, LENGTH-7)


def sample(root, arm):
    """Both deliveries, one copy. Check addresses without selecting on field data."""
    original = json.loads((read.HERE/'native.json').read_bytes())
    standalone = json.loads((read.HERE/'standalone.json').read_bytes())
    pin = dict(spindle=original['spindle'], loom=original['loom'],
               javascript=standalone['manifest'])[arm]
    base = root/arm
    path = base/'manifest.json'
    if booking.digest(path) != pin:
        raise ValueError('different record manifest')
    book = json.loads(path.read_bytes())
    for key, case in original['cases'].items():
        if not isinstance(case, dict):
            continue
        info, tape, signs = trial.read(base, key, book[key])
        bits = tape['lo'] > tape['hi']
        a, b = case['launches']
        e = case['edge']
        pair = b['label']-1, a['label']-1, e
        if (choice.choose(info, bits) != pair or b['label']+LENGTH > info['passes']
                or reader.layout(info).pair[e].tolist() != case['homes']):
            raise ValueError('changed transmitters')
        ledger = choice.disclosed(info, bits, pair)
        if ledger is None:
            raise ValueError('changed selection')
        yield key, pair, info, tape, signs, ledger


def groups(info, B, edge):
    incidence = (B != 0).astype(int)
    adj = incidence.T@incidence > 0
    dist = shortest_path(adj, directed=False, unweighted=True)[incidence[edge] != 0]
    d = dist.min(axis=0)
    for name, mask in [('near', (d >= 1) & (d <= 3)), ('far', d >= 7)]:
        homes = mask[np.asarray(info['faces'])].all(axis=1)
        edges = incidence[:, mask].sum(axis=1) == 2
        if edges[edge] or not homes.any() or not edges.any():
            raise ValueError('invalid band')
        yield name, homes, edges


@dataclass
class Meters:
    """Electric report, comparison report, independent guide and loop incidence."""
    x: np.ndarray
    y: np.ndarray
    guide: np.ndarray
    loops: np.ndarray | None = None


def cuts(D, homes, delta, opening, closing):
    d = D[homes]
    L = np.linalg.cholesky(d@d.T)
    root = solve_triangular(L, np.eye(len(d)), lower=True)
    electric = (closing[:-1]+opening[1:])/2 @ d.T @ root.T
    charge = delta[:-1, homes].cumsum(axis=0) @ root.T
    return Meters(electric, charge, charge)


def forces(B, edges, flux, opening, closing, z):
    b = B[edges]
    electric = flux[1:-1, edges]-np.diff(closing[:-1, edges], axis=0)
    guide = flux[1:-1, edges]-np.diff(opening[1:, edges], axis=0)
    # Smooth high-frequency noise in the guide only. Preserve the label indices.
    diff = np.diff(np.eye(len(guide)+1), axis=0)
    guide = np.linalg.solve(np.eye(len(guide))+3*diff@diff.T, guide)
    pad = ((1, 0), (0, 0))
    return Meters(np.pad(electric, pad), z[:-1]@b.T, np.pad(guide, pad), b)


def windows(pair, info, tape, signs):
    u, t, e = pair
    D, _, f, _, delta, _, o, c, z, B = balance.observations(info, tape, signs)
    for band, homes, edges in groups(info, B, e):
        for send, when in [('first', t), ('repeat', u)]:
            s = slice(when+1, when+1+LENGTH)
            yield 'charge', send, band, cuts(D, homes, delta[s], o[s], c[s])
            yield 'force', send, band, forces(B, edges, f[s], o[s], c[s], z[s])


def shifted(a):
    rows = a[CORE[None, :]-LAGS[:, None]]
    return rows-rows.mean(axis=1, keepdims=True)


def flat(a):
    return a.reshape(len(a), -1)


def products(meters):
    """Sufficient products. Never use electric or noisy loop outcomes to aim."""
    w = shifted(meters.guide)
    a = flat(w)
    x = np.stack([meters.x[CORE-i].ravel() for i in (0, 1)])
    y = flat(shifted(meters.y))
    gram = a@a.T
    if meters.loops is None:
        vx, vy = 1.5*gram, np.zeros_like(gram)
    else:
        # The same closing enters adjacent differences with opposite signs.
        d = flat(np.diff(w, axis=1, prepend=0., append=0.))
        b = flat(w@meters.loops)
        vx, vy = 3*d@d.T, (3*balance.ALPHA)*b@b.T
    return a@x.T, a@y.T, gram, vx, vy
