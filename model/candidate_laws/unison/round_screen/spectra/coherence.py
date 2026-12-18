"""Prefix-only natural mode forecasts from unforced deliveries. See COHERENCE.md."""
import argparse
import json
from pathlib import Path

import numpy as np

from .. import bands, geometry, receive
from .campaign import RUNS
from .catalogue import TICK
from .verify import digest

H, S = bands.H, bands.S
REPEATS = 199


def projection(root, cache):
    """Only the received records are projected. Never read simulator coordinates."""
    cache.mkdir(parents=True, exist_ok=True)
    system = None
    for level, seed in RUNS:
        key = f"L{level}-{seed}"
        folder = root/key
        manifest = json.loads((folder/'manifest.json').read_text())
        for name in ('home.json', 'pass.npz', 'versions.npz'):
            if digest(folder/name) != manifest['files'][name]:
                raise ValueError("file changed")
        log, tape, receipt = receive.both(seed, folder=folder)
        if (manifest['receipts'] != receipt or manifest['seed'] != seed or manifest['level'] != level
                or len(log['faces']) != 20*4**level
                or (0 in log['final_loads'] and 2 in log['final_loads'])
                or np.any(tape['rate'][:, :, 3])):
            raise ValueError("unverified, unfinished or driven")
        if level == 0:
            receive.loads(log, tape)
            cols = {}
        else:
            if system is None or previous != log['faces']:
                surface = geometry.chart(log['faces'])
                system = bands.modes(surface)
                previous = log['faces']
            k, _, rate, close, drive, _ = bands.project(log, tape, surface, system)
            cols = dict(k=k, rate=rate, close=close, drive=drive,
                        xyz=surface.xyz, area=surface.area, modes=system[1][:, :len(k)])
        np.savez(cache/(key+'.npz'), **cols, writes=log['passes'],
                 active=receipt['first']['active_sha256'])
        print(key, log['passes'], flush=True)
        del tape


def reference(k, drive, rng, samples):
    """Conditional Gaussian control, not observations. Preserve actual load impulses."""
    shape = (samples, len(k))
    x, p = np.sqrt(1.5) * rng.normal(size=(2, *shape))
    out = np.empty((samples, 2, len(drive), len(k)))
    f = np.sqrt(k)
    for j, impulse in enumerate(drive):
        a, b, c, d, e = rng.normal(size=(5, *shape))
        p += impulse - H*k*x/2 + np.sqrt(S*k/4)*a
        out[:, 0, j] = p + b/np.sqrt(2*S)
        x += H*p + np.sqrt(S/2)*c
        out[:, 1, j] = f*x + d/np.sqrt(S)
        p += -H*k*x/2 + np.sqrt(S*k/4)*e
    return out


def basis(theta, t):
    """Columns a,b in p = a cos − b sin and z = a sin + b cos."""
    phase = t[:, None]*theta
    mid = phase - theta/2
    return np.array([[np.cos(mid), -np.sin(mid)],
                     [np.sin(phase), np.cos(phase)]])


def forecast(data, theta):
    """Score frozen forecasts in two held time intervals, separately for rate and position."""
    n = data.shape[2]
    cut = n//2
    ages = np.arange(1, n+1)
    def fit(w):
        B = basis(w, ages)
        X = B[:, :, :cut]
        # Half the variance for rate relative to position.
        weights = np.array([2., 1.])
        gram = np.einsum('d,ditk,djtk->kij', weights, X, X)
        rhs = np.einsum('d,ditk,sdtk->ski', weights, X, data[:, :, :cut])
        coef = np.linalg.solve(gram, rhs[..., None])[..., 0]
        return coef, np.einsum('ski,ditk->sdtk', coef, B[:, :, cut:])
    coef, pred = fit(theta)
    _, fast = fit(theta*1.25)
    # Same two prefix amplitudes. Reverse the sense of evolution at cut.
    rev = basis(theta, 2*cut - ages[cut:])
    rev[0] = basis(theta, 2*cut + 1 - ages[cut:])[0]
    reverse = np.einsum('ski,ditk->sdtk', coef, rev)
    actual = data[:, :, cut:]
    def loss(err):
        halves = np.array_split(err, 2, axis=2)
        return np.stack([np.sum(h*h, axis=(2, 3)) for h in halves], axis=2)
    sq = loss(actual-pred)
    relative = {}
    for key, alt in (('zero', 0), ('static', data[:, :, :cut].mean(axis=2, keepdims=True)),
                     ('reverse', reverse), ('faster', fast)):
        den = loss(actual-alt)
        relative[key] = np.divide(den-sq, den, out=np.zeros_like(sq), where=den>0)
    worst = np.min(list(relative.values()), axis=(0, 2, 3))
    return worst, {key: x[0].tolist() for key, x in relative.items()}


def run(cache, repeats=REPEATS):
    runs = []
    for level, seed in RUNS:
        key = f'L{level}-{seed}'
        with np.load(cache/(key+'.npz'), allow_pickle=False) as data:
            n = int(data['writes'])
            item = dict(key=key, writes=n, sha256=str(data['active']), bands=[])
            runs.append(item)
            if level == 0:
                item['reason'] = 'only twelve corners and fewer than eight writes'
                continue
            for ell, g in enumerate(bands.groups()):
                k = data['k'][g]
                theta = 2*np.arcsin(H*np.sqrt(k)/2)
                span = ((n-n//2)//2-1)*min(theta)/(2*np.pi)
                row = dict(ell=ell, min_quarter_cycles=float(span),
                           forecast_hz=(theta/(2*np.pi*TICK)).tolist())
                item['bands'].append(row)
                if span < 1:
                    row['reason'] = 'less than one full cycle in each held quarter'
                    continue
                observed = np.stack((data['rate'][:, g], data['close'][:, g]))
                samples = reference(k, data['drive'][:, g],
                                    np.random.default_rng([5291, seed, ell]), repeats)
                # Recovery control added only to a copy. Loud coherent wave, then late inversion.
                wave = 8 * basis(theta, np.arange(1, n+1))[:, 0]
                plus, broken = observed+wave, observed+wave
                broken[:, n//2:] -= 2*wave[:, n//2:]
                scores, detail = forecast(np.concatenate(([observed, plus, broken], samples)), theta)
                row.update(min_skill=float(scores[0]), skills=detail, passed=bool(scores[0]>0),
                           injected=bool(scores[1]>0), inverted=bool(scores[2]>0),
                           null_passes=int(sum(scores[3:]>0)),
                           null_at_least_as_good=int(sum(scores[3:]>=scores[0])))
                print(key, ell, round(scores[0], 3), row['null_passes'], flush=True)
    eligible = [b for r in runs for b in r['bands'] if 'passed' in b]
    return dict(runs=runs, repeats=repeats, eligible=len(eligible),
                successes=sum(b['passed'] for b in eligible),
                injected=sum(b['injected'] for b in eligible),
                inverted=sum(b['inverted'] for b in eligible),
                expected=sum(b['null_passes'] for b in eligible)/repeats)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--reuse', action='store_true', help='use previously verified projections')
    args = parser.parse_args()
    if not args.reuse:
        projection(args.root, args.cache)
    report = run(args.cache)
    Path(__file__).with_suffix('.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print({k: v for k, v in report.items() if k != 'runs'})
