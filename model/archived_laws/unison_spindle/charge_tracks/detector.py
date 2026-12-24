"""Fifth-close tracks and longitudinal electric records of the two receivers."""
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtr

from ...chime import sphere
from ...unison import charge_modes, charge_paths
from ...unison_loom import balance
from . import audit

START = 5
NAMES = ('eight', 'complete')


@dataclass
class Track:
    origin: int
    sign: int
    end: int
    reason: str = 'stop'
    moves: list = field(default_factory=list)

    def sites(self):
        # Exclude the whole terminal write even for an intermediate meeting.
        sites = np.full(self.end-START, self.origin, dtype=int)
        for t, home in self.moves:
            sites[t-START:] = home
        return sites


def follow(info, d):
    """Erase both identifiers at every encounter, including contacts with no move."""
    words = sphere._codes(info).reshape(len(d), -1, 3).astype(int)
    load = words[:, :, -1].T//3 % 3
    first = load[START-1]
    paths = {int(i):Track(int(i), int(first[i]-1), len(load)) for i in np.flatnonzero(first != 1)}
    tag = np.where(first != 1, np.arange(len(d)), -1)
    contacts = charge_modes.contacts(info)
    a, b, slot, other = contacts
    np.testing.assert_array_equal(d[a, np.arange(len(a))], 1)
    left = words[a, START:, slot].T
    right = words[b, START:, other].T
    np.testing.assert_array_equal(left//9 % 3, right//27)
    np.testing.assert_array_equal(left % 3, right//3 % 3)
    flux = left//3 % 3-left//27
    np.testing.assert_array_equal(flux@d.T, np.diff(load[START-1:], axis=0))
    order = charge_paths.order(contacts)
    for t, (codes, current) in enumerate(zip(left, flux, strict=True), START+1):
        meet = (codes//27 != 1) & (codes//9 % 3 != 1)
        for e in order[(meet | (current != 0))[order]]:
            i, j = a[e], b[e]
            if meet[e]:
                for label in tag[[i, j]]:
                    if label >= 0:
                        track = paths[label]
                        track.end = t
                        track.reason = 'meeting' if codes[e]//27 == codes[e]//9 % 3 else 'cancel'
                tag[i] = tag[j] = -1
            else:
                tag[i], tag[j] = tag[j], tag[i]
                for site in (i, j):
                    if tag[site] >= 0:
                        paths[tag[site]].moves.append((t, int(site)))
    return list(paths.values()), load[START-1:]-1


@lru_cache(maxsize=2)
def instruments(faces, edges):
    """H reads a displacement. DᵀH reads it in independent electric components."""
    f = np.array(faces)
    d = np.array(edges)
    n = len(d)
    if n != 320:
        raise ValueError('expected a complete L2 settlement')
    adj = np.zeros((f.max()+1,)*2)
    adj[f, np.roll(f, 1, axis=1)] = 1.
    np.testing.assert_array_equal(adj, adj.T)
    degree = adj.sum(axis=1)
    values, v = eigh(np.diag(degree)-adj, np.diag(degree/6))
    if min(np.diff(values)[[0, 3, 8]]) < 1.e-4:
        raise ValueError('missing angular separation')
    low = v[f, 1:9].mean(axis=1)
    low = low@np.linalg.inv(np.linalg.qr(d.T@low, mode='r'))
    full = np.vstack((balance.whiten(d).T, np.zeros(n-1)))
    for h in (low, full):
        np.testing.assert_allclose((d.T@h).T@(d.T@h), np.eye(h.shape[1]), atol=1.e-10)
    return low, full


def fit(x, z, y):
    """No charge sign enters the regression. Allow one nuisance gain in each channel."""
    if len(x) < 2:
        return None
    x = x-x.mean(axis=0)
    z = z-z.mean(axis=0)
    norm = np.sum(z*z)
    if norm > 1.e-16:
        x -= z*(np.sum(x*z)/norm)
    power = np.sum(x*x)
    if power < 1.e-16:
        return None
    answer = np.einsum('ti,tij->j', x, y-y.mean(axis=0))/power
    return dict(q=answer.tolist(), se=float(np.sqrt(3/power)))


def windows(n):
    return [slice(0, n), slice(0, n//2), slice(n//2, n)]


def score(rows, sign):
    """Six channel checks, plus an intersection test on the two paired means."""
    def passed(r):
        if r is None:
            return False
        q = sign*np.array(r['q'])
        return bool(np.all(np.minimum(q-.5, 2*q) >= r['se']**2*np.log(20)))

    split = all(r is not None for r in rows)
    tail = None
    if split:
        z = [sign*sum(r['q'])/(np.sqrt(2)*r['se']) for r in rows[1:]]
        tail = float(ndtr(-min(z)))
    return dict(measured=rows[0] is not None, full=passed(rows[0]), split=split,
                repeat=all(map(passed, rows)), tail=tail)


def read(info, tape):
    """Use exactly the two levels available in the Collider's paired comparison."""
    d = balance.design(info)[0]
    tracks, loads = follow(info, d)
    edges = tuple(map(tuple, d.astype(int)))
    basis = instruments(tuple(map(tuple, info['faces'])), edges)
    inverse = audit.inverse(edges)
    closing = tape['close'][START-1:-1]
    opening = (tape['lo'][START:]+tape['hi'][START:])/2
    projections = []
    for h in basis:
        w = d.T@h
        projections.append(np.stack((closing@w, opening@w), axis=2))
    results = []
    for track in tracks:
        sites = track.sites()
        n = len(sites)
        other = loads[:n].copy()
        np.testing.assert_array_equal(other[np.arange(n), sites], track.sign)
        other[np.arange(n), sites] = 0
        record = {}
        for name, h, y in zip(NAMES, basis, projections, strict=True):
            x, z = h[sites], other@h
            answers = [fit(x[t], z[t], y[t]) for t in windows(n)]
            if name == 'complete':
                for t, result in zip(windows(n), answers, strict=True):
                    if len(sites[t]) >= 2:
                        audit.compare(sites[t], loads[:n][t], d, inverse, closing[:n][t],
                                      opening[:n][t], result)
            record[name] = dict(readings=answers, **score(answers, track.sign))
        results.append(record)
    return tracks, results
