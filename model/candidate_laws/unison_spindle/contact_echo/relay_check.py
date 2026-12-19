"""Audit selected markers on the matched Loom records, in reverse service layers."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_loom import reader
from .. import clock_trial as trial, trial_booking as booking
from ..paired_signals import standalone
from . import panel, relay, relay_signals as signals


def reconstruct(info, tape, row):
    z = relay.Relay(**row['relay'])
    layout = reader.layout(info)
    source, remote = appointments(info)[2][[z.gate, z.relay]]
    active = tape['lo'] > tape['hi']
    x = int(active[z.begin, source] == z.active)
    y = int(active[z.release, remote] == z.reply)
    if [x, y] != list(row['assignment']) or info['passes'] != row['reports']:
        raise ValueError('incorrect assignment')
    original = sphere._codes(info).reshape(layout.n, -1, 3)
    end = min(z.begin+33, info['passes'])
    profiles = {}
    for a, b in relay.CASES:
        settings = active.copy()
        settings[z.begin, source] = z.active == a
        settings[z.release, remote] = z.reply == b
        v = original.copy()
        loads = np.array(info['initial_loads'])
        for t in range(end):
            for ids in layout.visits:
                i, j = layout.pair[ids].T
                si, sj = layout.slot[ids].T
                m, n = loads[i], loads[j]
                u = (m+n+settings[t, ids])//2
                w = m+n-u
                v[i, t, si] = 27*m+9*n+3*u+w
                v[j, t, sj] = 27*n+9*m+3*w+u
                loads[i], loads[j] = u, w
            if (int(0 in loads)+2*int(2 in loads)) != info['stop_flags'][t+1]:
                raise ValueError('changed termination')
        np.testing.assert_array_equal(loads, original[:, end-1, 2]//3 % 3)
        profiles[a, b] = v, None
    np.testing.assert_array_equal(profiles[x, y][0], original)
    np.testing.assert_array_equal(profiles[0, 0][0], profiles[0, 1][0])
    off, on = [profiles[1, k][0][z.A] for k in (0, 1)]
    if (np.flatnonzero((off != on).any(axis=1))[0] != z.local
            or np.flatnonzero(off[:, 2]//3 % 3 != on[:, 2]//3 % 3)[0] != z.back):
        raise ValueError('incorrect first local record')
    neutral = profiles[0, 0][0]
    for (a, b), (v, _) in profiles.items():
        for station, cut, expected in ((z.B, z.receive, a), (z.A, z.back, a*b)):
            change = int(v[station, cut, 2])//3 % 3-int(neutral[station, cut, 2])//3 % 3
            if change != expected*z.unit:
                raise ValueError('different gate')
    return z, profiles, (x, y)


def votes(info, tape, row):
    """Use upper endpoint fluxes and a spectral link update. Rebuild votes as distances."""
    z, profiles, labels = reconstruct(info, tape, row)
    x, y = labels
    role = 'active' if x else 'blank'
    built = {}
    for prefix in (False, True):
        if prefix and info['passes'] < z.release+signals.PREFIX:
            continue
        table, edges = signals.forecasts(info, tape['lo'][0]-tape['hi'][0],
                                        z, profiles, direct=True, prefix=prefix)
        end = table.shape[1]
        # Work with each raw electric reading separately. Two readings
        # of one value reduce the variance by a factor two.
        for meter in signals.INSTRUMENTS:
            loop = meter == 'loop'
            forecast = table[:, :, :12] if loop else table[:, :, 12:]
            cuts = {'hidden':end} if prefix else {'before':z.local, 'full':end}
            for name, stop in cuts.items():
                evaluate = np.arange(z.release, stop)
                if loop:
                    obs = tape['rate'][evaluate][:, info['faces'][z.A]].reshape(len(evaluate), 12)
                else:
                    extra = evaluate[evaluate+1 < stop]
                    if not prefix:
                        extra = extra[extra+1 != z.local]
                    means = (tape['lo'][extra+1]+tape['hi'][extra+1])/2
                    obs = np.vstack((tape['close'][evaluate], means))[:, edges]
                    evaluate = np.r_[evaluate, extra]
                blank, left, right = forecast[:, evaluate]
                d = (right-left)/2
                if np.sum(d*d)/3 <= 1.e-14:
                    score = interaction = 0.
                else:
                    centre = (left+right)/2 if x else blank
                    # Compare squared distances to the two proposed readings.
                    def vote(mid):
                        error = obs-mid
                        return (2*y-1)*np.sum((error+d)**2-(error-d)**2)
                    score = vote(centre)
                    interaction = (2*x-1)*vote(centre+(2*y-1)*d/2)
                built[meter, name, role] = int(np.sign(score))
                if not prefix:
                    built[meter, name, 'interaction'] = int(np.sign(interaction))
    return built


def part(root, name, digest, markers):
    base = root/name/'loom'
    manifest = base/'manifest.json'
    if booking.digest(manifest) != digest:
        raise ValueError('wrong paired record')
    book = json.loads(manifest.read_bytes())
    if list(book) != panel.RELAYS[name]:
        raise ValueError('different preparation')
    result = []
    for key, row in book.items():
        if markers[key]['status'] == 'selected':
            info, tape, _ = trial.read(base, key, row)
            result.append(votes(info, tape, markers[key]))
    return result


def verify(root, markers, summary, workers):
    data = json.loads(summary.read_bytes())
    raw = markers.read_bytes()
    if data['kernel'] != standalone.KERNEL or sha256(raw).hexdigest() != data['markers_sha256']:
        raise ValueError('wrong source or marker list')
    selected = json.loads(raw)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(part, root, name, data['manifests'][name]['loom'],
                            {k:selected[k] for k in keys}) for name, keys in panel.RELAYS.items()]
    rows = [r for job in jobs for r in job.result()]
    if len(rows) != data['selection'].get('selected', 0):
        raise ValueError('different number of cases')
    for meter in signals.INSTRUMENTS:
        for name in ('before', 'full', 'hidden'):
            ref = (data['hidden'][meter] if name == 'hidden'
                   else data['meters'][meter+'_'+name])
            for role in ('active', 'blank', 'interaction'):
                if role not in ref:
                    continue
                key = (meter, name, role)
                v = [r[key] for r in rows if key in r]
                expected = ref[role]
                if [len(v), v.count(1), v.count(0)] != [expected[k] for k in ('n', 'wins', 'ties')]:
                    raise ValueError(f'vote changed for {key}')
    return len(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('markers', type=Path)
    parser.add_argument('summary', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    print(verify(args.root, args.markers, args.summary, args.workers))
