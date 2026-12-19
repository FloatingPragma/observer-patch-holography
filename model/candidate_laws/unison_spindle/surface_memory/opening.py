"""Forecast a signed trace at other homes using only the first Spindle report."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

from ...chime import sphere
from ...unison.candidate import appointments
from ...unison_loom import connection, reader
from ...unison_weave.continuity import endpoints
from .. import trial_booking as booking
from ..paired_signals.standalone import KERNEL
from ..registration import fresh, local_turn, split
from ..reunion_clocks import fresh as repeat
from . import mirror, reflections, returns, score

KEYS = [f'L2-{seed}' for seed in range(1762093, 1890093, 1000)]
RECEIPT = Path(__file__).with_name('opening.json')
LAGS = 7
TESTS = ('outside', 'two', 'three', 'early')


@dataclass(frozen=True)
class Source:
    home: int
    ids: np.ndarray
    contrasts: np.ndarray
    gain: np.ndarray


def select(slots, grid, first, contrast):
    """Expose the two possibilities in negative, positive order."""
    if first.shape != (grid.n, 3) or contrast.shape != (len(grid.pair),):
        raise ValueError('only the first visit to each contact')
    codes = first.astype(int)
    eligible = ((codes//27+codes//9 % 3) % 2 == 0).all(axis=1)
    if not eligible.any():
        return None
    z = np.sqrt(connection.S)*contrast/2
    strength = (np.sin(z[slots])**2).sum(axis=1)
    home = int(np.argmax(np.where(eligible, strength, -np.inf)))
    ids = slots[home]
    if np.any(contrast[ids] == 0):
        raise ValueError('tied comparison')
    pair = np.stack((contrast, contrast))
    pair[int(contrast[ids[0]] < 0), ids] *= -1
    gain = mirror.gains(grid, codes[:, None])[0]
    return Source(home, ids, pair, gain)


def audit(info, slots, grid, first, source):
    """The two alternative initializations must produce identical load reports."""
    visits, order, index, _, _ = appointments(info)
    schedules = [sphere._layers(order, visits, rev) for rev in (False, True)]
    for initial in source.contrasts:
        for layers in schedules:
            winners = (initial[index] > 0).astype(np.uint8)
            words = sphere._pass(np.array(info['initial_loads']), layers, winners)
            np.testing.assert_array_equal(words, first)
        other = select(slots, grid, words, initial)
        if other is None or other.home != source.home:
            raise ValueError('different selected home')
        for field in ('ids', 'contrasts', 'gain'):
            np.testing.assert_array_equal(getattr(other, field), getattr(source, field))


def predict(grid, mesh, source):
    drives = np.zeros((1, LAGS, len(grid.pair)))
    drives[0, 0] = source.gain
    return np.array([mirror.field_means(grid, mesh, x, [], drives)[0][0]
                     for x in source.contrasts])


def grade(forecast, answers, outside, distance):
    """None of the four decisions can use the answers of the excluded homes."""
    n = len(answers)
    lag = np.arange(1, LAGS+1)
    ahead = distance[None, :] > lag[:, None]
    left, right = forecast
    np.testing.assert_array_equal(left[ahead], right[ahead])

    def vote(indices, keep):
        a, b = left[indices][:, keep], right[indices][:, keep]
        delta = np.sum((b-a)*(answers[:len(a), keep]-(a+b)/2))
        return int(np.sign(delta))

    horizon = slice(n)
    return [vote(horizon, outside), vote(horizon, outside & (distance >= 2)),
            vote(horizon, outside & (distance >= 3)),
            vote(slice(-1, None), outside & (distance >= 2))]


def record(info, tape, geometry):
    np.testing.assert_array_equal(info['faces'], geometry.faces)
    if not info['passes']:
        return dict(status='no report')
    grid = reader.layout(info)
    slots, _ = endpoints(info)
    first = sphere._codes(info)[:, :3]
    contrast = tape['lo'][0]-tape['hi'][0]
    source = select(slots, grid, first, contrast)
    if source is None:
        return dict(status='no source')
    audit(info, slots, grid, first, source)
    forecast = predict(grid, connection.Mesh(info), source)
    outside, _ = geometry.regions(grid, source.ids)
    distance = geometry.distance[geometry.faces[source.home]].min(axis=0)
    answers = tape['rate'][1:1+LAGS]
    if not len(answers):
        return dict(status='no target')
    votes = grade(forecast, answers, outside, distance)
    return dict(status='graded', home=source.home, contacts=source.ids.tolist(),
                count=len(answers), votes=votes, positive=bool(contrast[source.ids[0]] > 0))


def distinguishable(yes, count):
    """Simultaneous conservative lower bound on average conditional total variation."""
    if not count:
        return 0.
    error = np.sqrt(np.log(len(TESTS)/.01)/(2*count))
    return max(0., float(2*(yes/count-error)-1))


def summarize(records):
    rows = [r for r in records.values() if r['status'] == 'graded']
    tests = {}
    for j, name in enumerate(TESTS):
        yes = sum((r['votes'][j] > 0) == r['positive'] for r in rows)
        ties = sum(r['votes'][j] == 0 for r in rows)
        tests[name] = dict(correct=yes, ties=ties, tail=float(binom.sf(yes-1, len(rows), .5)),
                           tv_lower=distinguishable(yes, len(rows)))
    return dict(graded=len(rows), short=sum(r['count'] < LAGS for r in rows),
                exclusions={k:sum(r['status'] == k for r in records.values())
                            for k in ('no report', 'no source', 'no target')}, tests=tests)


def run(root, keys, pins):
    records = {}
    for key, info, tape, _, _ in split.deliveries(root, keys=keys, manifests=pins):
        if not records:
            geometry = returns.chart(info)
        records[key] = record(info, tape, geometry)
    return dict(kernel=KERNEL, manifests=pins, tests=TESTS,
                results=summarize(records), records=records)


def earlier(local, reunion):
    """Apply the same fixed forecast to both older clock archives."""
    base = RECEIPT.parents[1]
    records = {}
    for root, keys, receipt in (
            (local, local_turn.KEYS, base/'registration/local_turn.json'),
            (reunion, repeat.KEYS, base/'reunion_clocks/repeat.json')):
        pins = json.loads(receipt.read_bytes())['manifests']
        panel = run(root, keys, pins)
        print(root, panel['results'])
        records.update(panel['records'])
    return summarize(records)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--earlier', type=Path, nargs=2, metavar=('LOCAL', 'REUNION'))
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--register', action='store_true')
    options.add_argument('--pilot', action='store_true')
    args = parser.parse_args()
    keys = score.KEYS if args.pilot else KEYS
    if args.generate:
        fresh.generate(args.root, args.generate, keys)
    if args.register:
        pins = {a:booking.digest(args.root/a/'manifest.json') for a in fresh.ARMS}
    else:
        path = score.RECEIPT if args.pilot else RECEIPT
        pins = json.loads(path.read_bytes())['manifests']
    results = run(args.root, keys, pins)
    if args.register:
        reflections.save(RECEIPT, results)
    elif not args.pilot and json.loads(RECEIPT.read_bytes())['records'] != results['records']:
        raise ValueError('different decisions')
    print(results['results'])
    if args.earlier:
        print(earlier(*args.earlier))
