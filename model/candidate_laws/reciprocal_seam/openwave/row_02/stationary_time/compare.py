"""Time a stationary charge with free local field readings on matched copies."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess

from ..catalogue_balance import listeners as lead

HERE = Path(__file__).resolve().parent
check = lead.require


def prediction(chart, a, b):
    """Independent first two field responses using all corners of each sampled face."""
    rims = list(zip(chart['left'], chart['right'], strict=True))
    flux = [-a, a, 0, 0, -2*b, 2*b, 0, 0]
    m = [F(6*f, k) for f, k in zip(flux, chart['corners'], strict=True)] + [F(0)]
    e = [(m[i]-m[j])/3 for i, j in rims]
    d = []
    for k, count in enumerate(chart['corners']):
        turn = sum(z*((i == k)-(j == k)) for z, (i, j) in zip(e, rims, strict=True))
        d.append(m[k]-2*turn/count)
    return [[F(0), F(0)], [e[0], e[2]],
            [e[s]+(d[rims[s][0]]-d[rims[s][1]])/3 for s in (0, 2)]]


def run(collider, archive=lead.ARCHIVE):
    base = collider.resolve() / 'docs/LSS'
    get = lead.native(archive, base)
    _, data = lead.geometry(get)
    chart = data['chart']
    check(chart['corners'] == [6, 6, 6, 12, 12, 6, 6, 30], 'Face calibration')
    check(chart['left'][:3] == [2, 6, 6] and chart['right'][:3] == [0, 2, 4], 'Edges')
    arms = json.loads((lead.HERE/'listeners.json').read_bytes())['arms']
    starts = {k: arms[k]['writes'][:2] for k in ('park', 'one', 'upper', 'double')}
    # Stop at the first receiver even on the two longer control routes.
    check(starts == dict(park=[0, 0], one=[0, 3], upper=[3, 0], double=[0, 3]), 'Starts')
    raw = json.loads(subprocess.check_output(
        ['node', HERE/'clocks.mjs', base], input=json.dumps(dict(chart=chart, starts=starts)).encode()))
    readings = {(r['label'], r['a'], r['b']): r['samples'] for r in raw}
    controls = {}
    for label in starts:
        for a, b in [(1, 0), (0, 1), (1, 1)]:
            v = [[F(x)-F(y) for x, y in zip(s, r, strict=True)] for s, r in zip(
                readings[label, a, b], readings[label, 0, 0], strict=True)]
            check(v == prediction(chart, a, b), 'Wrong clock response')
            controls[f'{a}{b}'] = [list(map(str, pair)) for pair in v]
    return dict(lead=79044661257994, release=lead.RELEASE, run=lead.RUN,
                manifest_sha256=lead.MANIFEST, index_sha256=lead.INDEX,
                first=data['sites'][:2], second=data['sites'][2:4],
                launch_changes=starts, units='e/3', responses=controls,
                calibrated_proper_time_difference=None, rest_energy=None)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('collider', type=Path)
    cli.add_argument('--verify', action='store_true')
    args = cli.parse_args()
    content = json.dumps(run(args.collider), indent=2)+'\n'
    if args.verify:
        check(content == (HERE/'readings.json').read_text(), 'Clock record differs')
        print('Verified two local hands and four preparations.')
    else:
        print(content, end='')
