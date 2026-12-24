"""Check the absolute doublet phase and compare two changes of detector frame."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..registration import local_turn, split
from . import panel, response, spatial, study

RECEIPT = Path(__file__).with_suffix('.json')
DIMS = np.array([3, 2])


def weights(length):
    """Give each lifted phase an error variance of 1/4 per step."""
    return .5+np.sqrt(3*DIMS**2/(8*length[:, None])-.25)


def signed_drive(info, grid):
    """Use only the first seven signed transfers. Check agreement at each end."""
    codes = sphere._codes(info).reshape(grid.n, -1, 3)[:, :panel.WIDTH-1].astype(int)
    a, b = grid.pair.T
    i, j = grid.slot.T
    gains = codes//3 % 3-codes//27
    low = gains[a, :, i].T
    np.testing.assert_array_equal(low, -gains[b, :, j].T)
    return low


def timing(theta, closing, opening, doublet):
    """Each preparation contributes a pair of totals, one for each clock convention."""
    height = (doublet[0]*np.exp(.5j*theta)).real
    selector = np.sin(opening/6)*height
    rotation = np.cumsum(closing, axis=0)/3
    delayed = np.vstack([np.zeros_like(rotation[:1]), rotation[:-1]])
    return [float(np.sum(selector*(doublet[1:]*np.exp(.5j*(theta+a))).imag))
            for a in (rotation, delayed)]


def rotate(records, level):
    angle = np.cumsum(level, axis=0)/3
    out = records.real.copy()
    out[1:] = (records[1:]*np.exp(1j*angle*np.array([-1/3, 1/2]))).real
    return out


def measure(info, tape, grid, chart):
    z, _ = response.inputs(tape)
    c = chart.turn.sign()
    closing = c.dot(tape['close'][:panel.WIDTH-1].T).T
    following = (tape['lo'][1:panel.WIDTH]+tape['hi'][1:panel.WIDTH])/2
    opening = c.dot(following.T).T
    real = tape['rate'][:panel.WIDTH]
    values = real[:, :, ::2]+1j*real[:, :, 1::2]
    totals = timing(c.dot(z), closing, opening, values[:, :, 1])
    a = weights(c.getnnz(axis=1))
    electric = closing[:, :, None]*a+opening[:, :, None]*(1-a)
    current = c.dot(signed_drive(info, grid).T).T
    free = np.cumsum(current, axis=0)[:, :, None]
    return z, rotate(values, electric), rotate(values, free), totals


def signed_tail(values):
    scale = np.linalg.norm(values)
    if not scale:
        return dict(score=None, tail=None)
    score = float(np.sum(values)/scale)
    return dict(score=score, tail=float(min(1., 2*np.exp(-score**2/2))))


def assess(x, y):
    lower = response.whiten(x)
    if lower is None:
        return dict(status='deficient')
    r = np.stack([response.projection(x, lower, v) for v in np.swapaxes(y, 0, 1)])
    return dict(status='graded', projections=r.tolist(),
                late=response.one_response(r[3:].sum(axis=0)/np.sqrt(5.)),
                common=response.rank_test(r.reshape(panel.WIDTH, 4), 2))


def analyse(root, keys, pins):
    observed, only, records, z, omitted = [], [], [], [], {}
    original = []
    for key, info, tape, _, _ in split.deliveries(root, keys=keys, manifests=pins):
        if info['passes'] < panel.WIDTH:
            omitted[key] = info['passes']
            continue
        grid = reader.layout(info)  # The appointment slots depend on this preparation.
        if not z:
            faces = info['faces']
            chart = response.circuits(grid)
        if info['level'] != 2 or info['faces'] != faces:
            raise ValueError('incompatible circuits')
        angles, electric, transfers, scores = measure(info, tape, grid, chart)
        original.append(tape['rate'][:panel.WIDTH, :, ::2].copy())
        z.append(angles)
        observed.append(electric)
        only.append(transfers)
        records.append(scores)
    if not z:
        raise ValueError('no complete windows')
    raw = chart.sources(np.stack(z))
    x = response.columns(raw)
    electric = np.stack(observed)
    nominal, delayed = np.asarray(records).T
    return dict(manifests=pins, complete=len(z), omitted=omitted,
                aligned=signed_tail(nominal), delayed=signed_tail(delayed),
                electric=assess(x, electric), transfers=assess(x, np.stack(only)),
                spatial=spatial.analyse(grid, raw, np.stack(original), electric))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    opt = parser.add_mutually_exclusive_group()
    opt.add_argument('--pilot', action='store_true')
    opt.add_argument('--register', action='store_true')
    args = parser.parse_args()
    path = Path(local_turn.__file__).with_suffix('.json') if args.pilot else study.RECEIPT
    saved = json.loads(path.read_bytes())
    result = analyse(args.root, local_turn.KEYS if args.pilot else panel.KEYS, saved['manifests'])
    if not args.pilot:
        study.compare(result['omitted'], saved['omitted'])
        for name in ('electric', 'transfers'):
            if result[name]['status'] == 'graded':
                study.compare(result[name]['projections'][0], saved['local']['projections'][0])
    if args.register:
        with RECEIPT.open('x', encoding='utf8', newline='\n') as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write('\n')
    elif not args.pilot:
        study.compare(result, json.loads(RECEIPT.read_bytes()))
    for name in ('electric', 'transfers'):
        print(name, {k:v for k, v in result[name].items() if k != 'projections'})
    print('complete', result['complete'], result['aligned'], result['delayed'])
    decoded = result['spatial']
    if decoded['status'] == 'graded':
        print('first', decoded['positive'], decoded['mixed'])
        for name in ('original', 'aligned'):
            print(name, decoded[name]['mixed'], decoded[name]['common'])


if __name__ == '__main__':
    main()
