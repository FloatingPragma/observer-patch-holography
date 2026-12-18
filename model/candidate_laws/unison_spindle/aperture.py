"""Are extended recording patches enough in the ordinary static-shell chart?"""
import json
from math import acosh, sqrt

import numpy as np

from . import shell, spacing
from .clock import HERE


def detector(tiles, direction):
    """Best bearing for a fixed source. Each tile is a small spherical triangle."""
    a, b = tiles, np.roll(tiles, -1, axis=1)
    normal = np.cross(a, b)
    normal /= np.linalg.norm(normal, axis=2, keepdims=True)
    signed = normal @ direction
    # Interior or closest normalized projection onto an edge, otherwise a vertex.
    projection = direction-normal*signed[:, :, None]
    projection /= np.linalg.norm(projection, axis=2, keepdims=True)
    edge = ((np.cross(a, projection)*normal).sum(2) >= 0) & (
        (np.cross(projection, b)*normal).sum(2) >= 0)
    options = np.concatenate([a, np.where(edge[:, :, None], projection, a)], axis=1)
    result = options[np.arange(len(a)), (options @ direction).argmax(1)]
    inside = (signed >= 0).all(1) | (signed <= 0).all(1)
    result[inside] = direction
    return result


def trial(record, triangles, scale):
    k = shell.KAPPA
    z = k*scale
    homes = record['homes']
    tile = triangles[homes]
    v = np.array(record['centre'])
    points = detector(tile, v/np.linalg.norm(v))
    bary = np.linalg.solve(tile.swapaxes(1, 2), points[:, :, None])[:, :, 0]
    if min(bary.ravel()) < -1.e-10 or max(abs((points*points).sum(1)-1)) > 1.e-10:
        raise ArithmeticError('outside detector')
    # Optical hyperboloid in units of the horizon radius.
    s = z*v
    t = sqrt(1+z*z)
    den = sqrt(1+z*z-s@s)
    maximum = float(max((t*t-z*(points@s))/den))
    time = acosh(maximum)/k
    if time < 1-1.e-9:
        return dict(verdict='fits', time=time)
    # A cap about its centroid contains the tile since it is geodesically convex.
    axes = tile.sum(axis=1)
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    widths = np.arccos(np.clip((tile*axes[:, None]).sum(2), -1., 1.)).max(axis=1)
    gap = np.arccos(np.clip(axes@axes.T, -1., 1.))-widths[:, None]-widths[None]
    i, j = np.unravel_index(gap.argmax(), gap.shape)
    lower = float(np.arcsinh(z*np.sin(gap[i, j]/2))/k)
    if lower > 1+1.e-8:
        return dict(verdict='too_far', time=time, pair=[homes[i], homes[j]], lower=lower)
    # A positive bound on a linear form at all vertices extends to their
    # normalized positive combinations. Use opposite signs for the two tiles.
    for i, j in zip(*np.triu_indices(len(tile), 1)):
        if axes[i] @ axes[j] > .85:
            continue
        directions = (tile[i, :, None]-tile[j, None]).reshape(-1, 3)
        directions = np.vstack([axes[i]-axes[j], directions])
        directions /= np.linalg.norm(directions, axis=1, keepdims=True)
        x = (directions @ tile[i].T).min(axis=1)
        y = (directions @ tile[j].T).max(axis=1)
        chord = np.where((x > 0) & (y < 0), x-y, 0.)
        best = int(chord.argmax())
        bound = float(np.arcsinh(z*chord[best]/2)/k)
        if bound > 1+1.e-8:
            return dict(verdict='too_far', time=time, pair=[homes[i], homes[j]],
                        lower=bound, normal=directions[best].tolist())
    # Separate control. Vary the source using the same set of addresses.
    # A positive result is checked by substitution. A failed search is open.
    for _ in range(40):
        new, _, _ = shell.centre(points)
        if np.linalg.norm(new-v) < 1.e-11:
            break
        v = new
        points = detector(tile, v/np.linalg.norm(v))
        s = z*v
        bound = acosh(max((t*t-z*(points@s))/sqrt(t*t-s@s)))/k
        if bound < 1-1.e-9:
            return dict(verdict='moved', time=time, centre=v.tolist(), alternative=bound)
    return dict(verdict='open', time=time)


def report(key, record):
    info, _, _, receipts = spacing.receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong archive')
    f = np.array(info['faces'])
    triangles = spacing.geometry.chart(f).xyz[f]
    scale = record['radius_in_local_periods']
    results = {}
    for kind in ('pair', 'affected', 'fixed'):
        data = [trial(record['sources'][str(r['edge'])] if kind == 'fixed' else r[kind],
                      triangles, scale) for r in record['tests']]
        results[kind] = dict(moved=sum(r['verdict'] == 'moved' for r in data),
                             fits=sum(r['verdict'] == 'fits' for r in data),
                             too_far=sum(r['verdict'] == 'too_far' for r in data),
                             open=sum(r['verdict'] == 'open' for r in data), records=data)
    return results


if __name__ == '__main__':
    out = {k: report(k, r) for k, r in json.loads((HERE/'shell.json').read_bytes()).items()}
    for k, r in out.items():
        print(k, [[s['fits'], s['moved'], s['too_far'], s['open']] for s in r.values()])
    (HERE/'aperture.json').write_text(json.dumps(out, separators=(',', ':'))+'\n')
