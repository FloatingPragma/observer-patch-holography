"""What movement of the two hands is resolvable on the crossed contacts?"""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import xlogy
from scipy.stats import binomtest

from ...unison_loom import reader
from .. import clock, clock_trial, trial_booking as booking
from ..registration import envelope, predict, replay, terminal
from . import crossed, timing

N = 192
# Opening home, first and last report from reset, receiving home.
SIGNS = ((7, 23, 23, 6), (7, 24, 24, 78), (7, 25, 34, 4), (7, 35, 35, 78),
         (7, 36, 38, 6), (7, 39, 39, 4), (7, 40, 40, 5), (7, 41, 41, 5),
         (78, 36, 36, 73))
LOG_LIMIT = np.log(200.)
SLACK = 1e-8


def design(info, tape, fired):
    """The firing mask locates signs. No sign value enters the design."""
    if fired.dtype != bool:
        raise TypeError('withhold every sign')
    end = terminal.WIDTH
    view = dict(info, passes=end)
    mask = fired[:end]
    rows = clock.design(view, tape['lo'][:end]-tape['hi'][:end], mask.astype(int))
    origins, _ = clock_trial.routes(view, reader.layout(view), rows, mask)
    take = ((origins == 7) & (rows['write']-rows['age'] >= 23) & (rows['write'] <= 42)
            | (origins == 78) & (rows['write']-rows['age'] >= 36) & (rows['write'] <= 38))
    ids = np.flatnonzero(take)
    ids = ids[np.lexsort((rows['write'][ids], origins[ids]))]
    selected = envelope.settings(rows[ids])
    windows = np.column_stack((origins[ids], selected['write']-selected['age'],
                               selected['write']-1, selected['receiver']))
    np.testing.assert_array_equal(windows, SIGNS)
    angles = np.vstack(([0., 0.], timing.NATIVE, timing.calibration()))
    direct = replay.direct(view, tape, angles, all_signs=True)
    fitted = np.column_stack([abs(clock.amplitude(rows, *a))**2 for a in angles])
    np.testing.assert_allclose(fitted, direct, atol=SLACK, rtol=0.)
    return selected, ids, direct


def log_likelihood(count, p):
    return (xlogy(count, p)+xlogy(N-count, 1-p)).sum(axis=-1)


def cover(data, count, forecast, depth=11):
    """Outer cover of angle pairs. Drop a box only using a likelihood upper bound."""
    n = int(data['age'].max())
    k = np.arange(n+1)
    a, b = data['poly'][:, :n+1], data['high']
    age = data['age']
    slope = abs(a)@k+abs(b)*age
    cutoff = log_likelihood(count, forecast)-LOG_LIMIT-1e-6
    boxes = np.zeros((1, 2), int)
    for level in range(1, depth+1):
        radius = np.pi/2**level
        boxes = (2*boxes[:, None]+np.array([[0, 0], [1, 0], [0, 1], [1, 1]])).reshape(-1, 2)
        keep = []
        for i in range(0, len(boxes), 4096):
            x, y = ((2*boxes[i:i+4096]+1)*radius).T
            center = abs(np.exp(-1j*np.outer(x, k))@a.T + np.exp(-1j*np.outer(y, age))*b)
            margin = radius*slope+SLACK
            low = np.maximum(0., center-margin)**2
            high = np.minimum(1., center+margin)**2
            best = np.clip(count/N, low, high)
            keep.append(log_likelihood(count, best) >= cutoff)
        boxes = boxes[np.concatenate(keep)]
        if not len(boxes):
            break
    return boxes


def spans(axis):
    if not len(axis):
        return []
    x = np.unique(axis)
    parts = np.split(x, np.flatnonzero(np.diff(x) != 1)+1)
    return [[int(q[0]), int(q[-1])+1] for q in parts]


def lower_motion(interval, stopped):
    """Lower bound on ray angle, with a small allowance on both probabilities."""
    def angle(p):
        return np.arcsin(np.sqrt(np.clip(p, 0., 1.)))

    lo, hi = interval
    return max(0., angle(lo-SLACK)-angle(stopped+SLACK),
               angle(stopped-SLACK)-angle(hi+SLACK))


def summary(data, count, angles, native):
    stopped = abs(clock.amplitude(data, 0., 0.))**2
    expected = abs(clock.amplitude(data, *native))**2
    forecast = predict.predict(data, angles)
    boxes = cover(data, count, forecast)
    ci = np.array([binomtest(int(c), N).proportion_ci(confidence_level=.998) for c in count])
    movement = np.array([lower_motion(v, p) for v, p in zip(ci, stopped, strict=True)])
    segments = [movement[:2].sum(), movement[3:5].sum(), movement[5:8].sum(), movement[8]]
    return dict(positive=count.tolist(), stopped=stopped.tolist(), native=expected.tolist(),
                intervals=ci.tolist(), lower=movement.tolist(), segments=segments,
                excess=segments[0]+segments[2], complete=movement[:8].sum(),
                reference=angles.tolist(), cells=len(boxes), grid=2048,
                low=spans(boxes[:, 0]), high=spans(boxes[:, 1]),
                log_over_native=float(log_likelihood(count, forecast)-log_likelihood(count, expected)))


def verify_draws(index, j, signs, probabilities):
    """Provenance only. Independently check every detector draw in the prefix."""
    stream = (638000 if j == 0 else 637000)+index
    noise = np.random.default_rng([4286093, stream]).random(len(probabilities))
    np.testing.assert_array_equal(noise < probabilities, signs[signs != 0] > 0)


def audit(root, base):
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())
    original = base/crossed.ORIGINAL/'spindle'
    manifest = original/'manifest.json'
    if booking.digest(manifest) != ref['manifests'][crossed.ORIGINAL]['spindle']:
        raise ValueError('wrong preparation')
    info, tape, signs = clock_trial.read(original, crossed.KEY,
                                        json.loads(manifest.read_bytes())[crossed.KEY])
    data, ids, direct = design(info, tape, signs != 0)
    count = np.zeros((2, len(data)), int)
    receipts = sha256()
    for i in range(N):
        for j, arm in enumerate(crossed.ARMS):
            folder = root/f'hand-{i}'/arm
            path = folder/'manifest.json'
            receipts.update(bytes.fromhex(booking.digest(path)))
            entry = json.loads(path.read_bytes())[crossed.KEY]
            for f in ('home.json', 'pass.npz'):
                if entry['files'][f] != ref['original'][arm][f]:
                    raise ValueError('changed transactions or field')
            _, _, actual = clock_trial.read(folder, crossed.KEY, entry)
            np.testing.assert_array_equal(actual != 0, signs != 0)
            prefix = actual[:terminal.WIDTH]
            answers = prefix[prefix != 0][ids] > 0
            np.testing.assert_array_equal(answers, actual[data['write']-1, data['receiver']] > 0)
            verify_draws(i, j, prefix, direct[:, j+1])
            count[j] += answers
    learned = timing.calibration()
    return dict(key=crossed.KEY, kernel=ref['kernel'], receivers=ref['receivers'], repeats=N,
                manifests_sha256=receipts.hexdigest(), signs=SIGNS,
                observations={a:summary(data, count[j], learned[j], timing.NATIVE[j])
                              for j, a in enumerate(crossed.ARMS)})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('base', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.generate:
        crossed.generate(args.root, args.generate, args.workers,
                         repeats={f'hand-{i}':crossed.ORIGINAL for i in range(N)})
    body = json.dumps(audit(args.root, args.base), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
