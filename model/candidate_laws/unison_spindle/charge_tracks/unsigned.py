"""Recover paths and subtract every other moving source using unsigned contact records."""
from dataclasses import dataclass, field

import numpy as np

from ...chime import sphere
from ...unison import charge_modes, charge_paths
from ...unison_loom import balance
from . import detector


@dataclass
class Route:
    origin: int
    end: int
    reason: str = 'stop'
    moves: list = field(default_factory=list)


def trace(contacts, occupied):
    """Only before/after bits for a non-unit holding. No distinction between 0 and 2."""
    if occupied.dtype != bool:
        raise ValueError('only unsigned indicators')
    n, count, _ = occupied.shape
    a, b, slot, other = contacts
    order = charge_paths.order(contacts)
    homes = np.flatnonzero(occupied[:, 0, -1])
    tracks = [Route(int(i), detector.START+count-1) for i in homes]
    at = np.full(n, -1)
    at[homes] = np.arange(len(homes))
    sites = np.full((count, len(homes)), -1, int)
    sites[0] = homes
    for t in range(1, count):
        start = occupied[:, t, 0]
        if not np.array_equal(start, at >= 0):
            raise ValueError('broken route')
        before, after = occupied[a, t, slot], occupied[a, t, slot+1]
        meets = before & occupied[b, t, other]
        changed = before ^ after
        if not np.array_equal(changed, occupied[b, t, other] ^ occupied[b, t, other+1]):
            raise ValueError('unpaired change')
        for e in order[(meets | changed)[order]]:
            i, j = a[e], b[e]
            if (at[i] >= 0) != before[e] or (at[j] >= 0) != occupied[j, t, other[e]]:
                raise ValueError('incompatible contact')
            if meets[e]:
                for tag in at[[i, j]]:
                    if tracks[tag].reason == 'stop':
                        tracks[tag].end = detector.START+t
                        tracks[tag].reason = 'cancel' if changed[e] else 'meeting'
                # Equal holdings stay for the background only. Never extend identity.
                if changed[e]:
                    at[i] = at[j] = -1
            else:
                if at[i] < 0 and at[j] < 0:
                    raise ValueError('pair creation outside this instrument')
                at[i], at[j] = at[j], at[i]
                site = i if at[i] >= 0 else j
                path = tracks[at[site]]
                if path.reason == 'stop':
                    path.moves.append((detector.START+t, int(site)))
        if not np.array_equal(occupied[:, t, -1], at >= 0):
            raise ValueError('unexplained closing')
        sites[t, at[at >= 0]] = np.flatnonzero(at >= 0)
    return tracks, sites


def fit(paths, tag, y):
    """Project away the span of all other paths, including terminated segments."""
    if len(paths) < 2:
        return None
    design = (paths-paths.mean(axis=0)).transpose(0, 2, 1).reshape(-1, paths.shape[1])
    x = design[:, tag]
    other = np.delete(design, tag, axis=1)
    other = other[:, np.sum(other**2, axis=0) >= 1.e-16]
    if other.shape[1]:
        weights = np.linalg.lstsq(other, x, rcond=1.e-12)[0]
        x = x-other@weights
    power = x@x
    if power < 1.e-16:
        return None
    np.testing.assert_allclose(x@design, power*np.eye(len(design.T))[tag], atol=1.e-9, rtol=0.)
    q = x@(y-y.mean(axis=0)).reshape(-1, 2)/power
    return dict(q=q.tolist(), se=float(np.sqrt(3/power)))


def measure(contacts, occupied, h, levels):
    routes, sites = trace(contacts, occupied)
    # Index -1 for cancellation reads the zero vector.
    lookup = np.vstack((h-h.mean(axis=0), np.zeros(h.shape[1])))
    design = lookup[sites[:-1]]
    rows = []
    for i, path in enumerate(routes):
        windows = detector.windows(path.end-detector.START)
        rows.append([fit(design[t], i, levels[t]) for t in windows])
    return routes, rows


def replay(info, tape):
    d = balance.design(info)[0]
    words = sphere._codes(info).reshape(len(d), -1, 3).astype(int)
    occupied = np.concatenate((words[:, :, :1]//27, words//3 % 3), axis=2) != 1
    _, h = detector.instruments(tuple(map(tuple, info['faces'])), tuple(map(tuple, d.astype(int))))
    w = d.T@h
    closing = tape['close'][detector.START-1:-1]
    opening = (tape['lo'][detector.START:]+tape['hi'][detector.START:])/2
    levels = np.stack((closing@w, opening@w), axis=2)
    return measure(charge_modes.contacts(info), occupied[:, detector.START-1:], h, levels)


def check(result, paths, lines):
    routes, rows = result
    for route, readings, path, track in zip(routes, rows, paths, lines, strict=True):
        if (route.origin, route.end, route.reason, route.moves) != (
                path.origin, path.end, path.reason, path.moves):
            raise ValueError('inconsistent path')
        for new, old in zip(readings, track['complete']['readings'], strict=True):
            if new and (not old or new['se'] < old['se']-1.e-8):
                raise ValueError('more free backgrounds cannot improve resolution')
        track['unsigned'] = dict(readings=readings)
