"""Compare emitter and receiver readings between repeat contacts on growing views."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import f

from . import crossing, fresh, predict, split, station


def spectral_cover(d, bits, angles, size=2048, *, limit=crossing.LIMIT):
    """Bound the likelihood ratio on the full two-angle torus."""
    ref = predict.predict(d, angles)
    # Set the third angle to zero. A common dummy multiplicity groups equal ages.
    freq, coeff = crossing.polynomial(d, np.ones(len(d), int), bits, ref)
    freq = freq[:, :2]
    r = np.pi/size
    offset = np.asarray(angles)-np.pi+r
    z = coeff*np.exp(-1j*(freq@offset))
    curvature = abs(z)@(np.abs(freq).sum(axis=1)**2)

    def mesh(w):
        a = np.zeros((size, size), complex)
        np.add.at(a, tuple((freq % size).T), w)
        return np.fft.fft2(a).real.copy()

    lower = mesh(z)
    for j in range(2):
        lower -= r*np.abs(mesh(-1j*freq[:, j]*z))
    lower -= .5*r*r*curvature
    cells = np.argwhere(lower <= limit+1.e-6)
    if not len(cells):
        raise ArithmeticError('even the frozen pair failed')
    left = offset+2*r*cells.min(axis=0)-r
    right = offset+2*r*cells.max(axis=0)+r
    return dict(n=len(bits), cover=np.column_stack([left, right]).tolist(),
                cells=len(cells), width=2*r, remainder=float(.5*r*r*curvature))


def rate_ratio(sent, received):
    """On the stated chart take target turn divided by source turn."""
    return [[c/b, d/a] if min(a, c) > 0 else None
            for (a, b), (c, d) in zip(sent, received, strict=True)]


def sign_comparison(sample, angles):
    data, bits, scaled = map(np.concatenate, zip(*sample, strict=True))
    out = {}
    for j, arm in enumerate(fresh.ARMS):
        turn = angles[j]
        p = predict.predict(data, turn)
        q = np.clip(scaled[:, j], 1.e-12, 1-1.e-12)
        lr = np.where(bits[:, j], np.log(p/q), np.log((1-p)/(1-q)))
        out[arm] = dict(log_against_growth=float(lr.sum()),
                        **spectral_cover(data, bits[:, j], turn))
    return out


def variance_ratio(first, second, risk=.001):
    """Confidence set for the second variance divided by the first at zero mean."""
    ratio = (second@second/len(second))/(first@first/len(first))
    q = f.ppf([1-risk/2, risk/2], len(second), len(first))
    return dict(counts=[len(first), len(second)], ratio=float(ratio), interval=(ratio/q).tolist())


def paired_slopes(rows):
    """Keep only the direction in each disjoint pair, allowing a scale per pair."""
    data = np.asarray(rows).reshape(-1, 2, 4)
    if np.any(data[:, :, 1] != [0, 1]) or np.any(data[:, 0, 0] != data[:, 1, 0]):
        raise ValueError('inconsistent earlier and later readings')
    early, late = data[:, :, 2].T**2
    ratio = 3*np.log(data[:, 1, 3]/data[:, 0, 3])
    if not np.all(np.isfinite(ratio) & (ratio >= 0)):
        raise ValueError('invalid changes in coverage')
    use = (ratio > 0) & (early+late > 0)
    if not use.any():
        return dict(n=0, log_against_growth=0., powers=[None, None])
    a, b = early[use], late[use]
    with np.errstate(divide='ignore'):
        left, right = np.log(a/(a+b)), np.log(b/(a+b))
    delta = ratio[use]/2

    def score(power):
        return float(np.logaddexp(left+power*delta, right-power*delta).sum())

    def endpoint(direction):
        lo, hi = 0., 1.
        while score(direction*hi) <= crossing.LIMIT+1.e-6:
            hi *= 2
            if hi > 1.e6:
                return None
        for _ in range(44):
            mid = (lo+hi)/2
            if score(direction*mid) <= crossing.LIMIT+1.e-6:
                lo = mid
            else:
                hi = mid
        return direction*hi

    return dict(n=int(use.sum()), log_against_growth=score(1/3),
                powers=[endpoint(-1), endpoint(1)])


def noise_comparison(rows):
    role, late, residual, increase = np.asarray(rows).T
    if not np.all((0 < increase) & (increase <= 1)):
        raise ValueError('invalid history weights')
    # Density of the direction alone. The common scale cancels.
    power = residual**2
    log_ratio = .5*(np.log(increase).sum() +
                    len(power)*np.log(np.mean(power/increase)/power.mean()))
    return dict(variance=float(power.mean()), log_against_growth=float(log_ratio),
                target_over_source=variance_ratio(residual[role == 0], residual[role == 1]),
                second_over_first=variance_ratio(residual[late == 0], residual[late == 1]))


def report(root):
    fit = json.loads((predict.HERE/'learned.json').read_bytes())
    # Choose the signed representatives nearest zero for both comparisons.
    angles = np.angle(np.exp(1j*np.array([fit[a]['constant']['angles'] for a in fresh.ARMS])))
    cases, noise, source, target = {}, [], [], []
    for key, *args in split.deliveries(root):
        details, selected, rows = station.panel(*args, angles)
        cases[key] = details
        noise.extend(rows)
        source.append(selected[0])
        target.append(selected[1])
    totals = {k:sum(v[k] for v in cases.values()) for k in ('repeats', 'pairs', 'labels')}
    emit, receive = [sign_comparison(sample, angles) for sample in (source, target)]
    ratios = {a:rate_ratio(emit[a]['cover'], receive[a]['cover']) for a in fresh.ARMS}
    example = max(cases, key=lambda k:cases[k]['longest']['record'][0]
                  if cases[k]['longest'] is not None else -1)
    return dict(totals=totals, key=example, interval=cases[example]['longest'],
                source=emit, target=receive, ratios=ratios, noise=noise_comparison(noise),
                paired=paired_slopes(noise),
                pairs={k:v['pairs'] for k, v in cases.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), indent=2, allow_nan=False))
