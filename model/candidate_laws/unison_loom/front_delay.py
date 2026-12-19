"""What reaches six separate loop meters before they can identify the opening?"""
import json

import numpy as np
from scipy.special import ndtr, ndtri

from . import delay_readings, field_tag, reach, reader
from .latency import packet


COUNT = 64
WORDS = np.arange(COUNT)
SPOKES = np.arange(6)
BITS = (WORDS[:, None] >> SPOKES) & 1
PREFIXES = (1, 2, 3, 6, 12, 18, 24, 32, 44)


def wheel(B):
    """First six spokes with distinct receivers two steps out, by address."""
    distance = delay_readings.groups(B)[2]
    for hub in range(len(distance)):
        neighbors = np.flatnonzero(distance[hub] == 1)
        if len(neighbors) != 6:
            continue
        lone = (distance[hub] == 2) & ((distance[neighbors] == 1).sum(axis=0) == 1)
        rays = [np.flatnonzero(lone & (distance[i] == 1)) for i in neighbors]
        if all(len(ray) for ray in rays):
            edges = [np.flatnonzero(B[:, i]*B[:, hub])[0] for i in neighbors]
            return hub, np.array(edges), np.array([a[0] for a in rays])
    raise ValueError('no wheel on this layout')


def candidates(z, edges):
    """Vary the six folded magnitudes. No parity or true bit enters the menu."""
    if np.shape(edges) != (6,) or len(np.unique(edges)) != 6:
        raise ValueError('need six distinct settings')
    x = z[edges]
    u = 2*ndtr(abs(x))-1
    if np.any((u <= 0) | (u >= 1)):
        raise ValueError('unresolved folded magnitude')
    key = (u >= .5).astype(int)
    cell = delay_readings.BIN
    low = (np.floor((u % .5)/cell)+.5)*cell
    options = np.tile(z, (COUNT, 1))
    options[:, edges] = np.sign(x)*ndtri((1+low+.5*BITS)/2)
    return options, int(key @ (1 << SPOKES))


def forecasts(info, settings, gains, rays, *, independent=False, force=True):
    mesh = reader.layout(info)
    if independent:
        return np.stack([reach.independent(info, row, gains)[:, rays] for row in settings])
    return np.stack([field_tag.predict(mesh, row, gains, force=force)[:, rays]
                     for row in settings])


def pairs(means):
    """Each conditional comparison differs in one spoke with the other five fixed."""
    low = np.stack([WORDS[BITS[:, k] == 0] for k in SPOKES])
    return means[low+(1 << SPOKES[:, None])]-means[low]


def trial(key, stop=44):
    info, tape, _, gains, _, _, _, B = packet(key)
    if stop < 3 or stop > len(gains):
        raise ValueError('need at least three active writes and a complete window')
    hub, edges, rays = wheel(B)
    z = (tape['lo'][0]-tape['hi'][0])*np.sqrt(reader.S)/2
    settings, truth = candidates(z, edges)
    forecast = forecasts(info, settings, gains[:stop], rays)
    check = forecasts(info, settings, gains[:3], rays, independent=True)
    control = forecasts(info, settings, gains[:3], rays, force=False)
    if np.any(pairs(control)):
        raise ValueError('remote response without loop force')
    if not np.allclose(check, forecast[:, :3], rtol=0., atol=1.e-10):
        raise ValueError('independent first responses disagree')
    direct = reach.independent(info, z, gains[:stop])[:, rays]
    gap = np.linalg.norm(pairs(forecast[:, :3]), axis=-1)
    # Distances from each of the two ends of the changed edge to each meter.
    dist = delay_readings.groups(B)[2]
    target = np.stack([dist[B[e] != 0][:, rays].min(axis=0) for e in edges])
    if not np.array_equal(target, 2-np.eye(6, dtype=int)):
        raise ValueError('unexpected distances')
    labels = np.arange(3)[None, None, :, None]
    first = np.take_along_axis(gap, target[:, None, None, :], axis=2)[:, :, 0]
    if np.any(gap*(labels < target[:, None, None, :])) or np.min(first) <= 1.e-8:
        raise ValueError('unexpected first response')
    return dict(hub=hub, edges=edges.tolist(), rings=rays.tolist(), truth=truth,
                smallest=float(first.min()), check=float(np.max(abs(check-forecast[:, :3]))),
                unbinned=float(np.max(abs(direct-forecast[truth])))), forecast, tape['rate'][:stop, rays]


def half_distance(means):
    delta = pairs(means)
    return .5*np.sqrt(reader.S*np.cumsum((delta**2).sum(axis=(3, 4)), axis=2))


def scores(raw, means):
    errors = raw[None]-means
    return -.5*reader.S*np.cumsum((errors**2).sum(axis=(2, 3)), axis=1)


def tail(scores, truth):
    """Count all assignments of the independently masked words, including ties."""
    margin = scores-scores[np.arange(len(scores)), truth, None]
    v = np.array([0.])
    for row in margin[:-1]:
        v = (v[:, None]+row).ravel()
    return int(np.searchsorted(np.sort(-margin[-1]), v+1.e-7, side='right').sum())


def summary(trials):
    facts = [row for row, _, _ in trials]
    truth = np.array([row['truth'] for row in facts])
    means = [mu for _, mu, _ in trials]
    distance = np.stack([half_distance(mu) for mu in means])
    ll = np.stack([scores(y, mu) for _, mu, y in trials])
    cut = (distance < ndtri(.95)).sum(axis=-1)+1
    reached = cut[cut <= distance.shape[-1]]
    when = dict(median=float(np.median(reached)) if reached.size else None,
                earliest=int(reached.min()) if reached.size else None,
                latest=int(reached.max()) if reached.size else None,
                unresolved=int(cut.size-reached.size))
    result = {}
    for t in PREFIXES:
        if t > ll.shape[-1]:
            break
        s = ll[:, :, t-1]
        answer = s[np.arange(len(s)), truth]
        # Include all tied or numerically indistinguishable competitors.
        ranks = (s >= answer[:, None]-1.e-7).sum(axis=1)
        result[t] = dict(ranks=ranks.tolist(), tail=tail(s, truth),
                         best_bit=float(ndtr(distance[..., t-1].max())))
    return dict(cases=facts, when=when, prefixes=result)


def run():
    return summary([trial(key) for key in delay_readings.KEYS if key.startswith('L2-')])


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
