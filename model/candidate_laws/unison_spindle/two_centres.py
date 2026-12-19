"""Matched opening questions on two homes' own loop meters."""
import json

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.sparse.csgraph import shortest_path

from ..chime import sphere
from ..unison.round_screen import geometry
from ..unison_loom import carrier, reader
from . import clock, launch_radius, round_trip, sender_hand, spread
from .clock import HERE, LOW, RHO

T = 44
HALF = 1 << 37
HOMES = [0, 319]


def layout(info):
    C, _ = carrier.oriented(info)
    V, _, roots, _ = carrier.spatial(C)
    V = spread.unit(V)
    corners = np.asarray(info['faces'])[HOMES]
    path = shortest_path(C.T@C < 0, directed=False, unweighted=True).astype(int)
    # On level two each original edge has four steps.
    mid = np.flatnonzero((path[roots] == 2).sum(0) == 2)
    if len(mid) != 30 or not np.array_equal(np.sort(mid), np.arange(12, 42)):
        raise ValueError('wrong subdivision')
    poles = np.r_[roots, mid]
    use = path[poles][:, corners].min(axis=(1, 2)) > 1
    sources = poles[use]
    xyz = geometry.chart(np.asarray(info['faces'])).xyz
    a = np.sqrt(len(info['faces'])*6*np.sqrt(3)/(16*np.pi))
    positions = a*spread.unit(xyz[corners].sum(1))
    return dict(C=C, V=V, faces=corners, sources=sources,
                round_shift=xyz[sources]@(positions[0]-positions[1]),
                separation=float(np.linalg.norm(positions[0]-positions[1])),
                n=V[sources], receivers=spread.unit(V[corners].sum(1)),
                start=path[sources][:, corners].min(2)-1,
                rings=[np.flatnonzero(C[:, i]) for i in sources])


def encoded(z):
    mag = np.floor((2*ndtr(abs(z))-1)*(2*HALF)).astype(np.int64)
    if np.any(mag >= 2*HALF) or np.any(z == 0):
        raise ArithmeticError('ambiguous comparison')
    return np.sign(z), mag


def opening(sign, mag):
    return sign*ndtri(.5+(mag+.5)/(4*HALF))


def word(mag, ring):
    """Base for a blind comparison. Reveal parities, remove the first high bit."""
    b = int(mag[ring[0]] >= HALF)
    base = mag.copy()
    base[ring] ^= b*HALF
    return base, b


def local(y, faces):
    return y[:T, faces].reshape(T, 2, 12).transpose(1, 0, 2)


def assignments(info, contrast):
    m = reader.layout(info)
    code = sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], :, m.slot[:, 0]].T.astype(int)
    gains = (code//3 % 3-code//27)[:T]
    z = contrast[0]/np.sqrt(12)
    return m, gains, z


def analyser(pair):
    common = spread.unit(pair[:, 1]+pair[:, 0])
    d = (pair[:, 1]-pair[:, 0])/2
    v = d-spread.dot(common, d)[..., None]*common
    weak = np.linalg.norm(v, axis=-1) < 1.e-4
    rotation = common.reshape(*common.shape[:-1], 6, 2)[..., ::-1]*[-1, 1]
    v[weak] = rotation.reshape(v.shape)[weak]
    return spread.unit(v)


def observe(key, receipts):
    info, tape, _ = round_trip.receive(key, receipts)
    design = layout(info)
    faces = design['faces']
    m, gains, z = assignments(info, tape['lo']-tape['hi'])
    sign, mag = encoded(z)

    def read(indices):
        return local(round_trip.predict(m, opening(sign, indices), gains)[0], faces)

    # Cache the common branch, then always sort the pair before analysis.
    common = read(mag)
    alternatives, answers = [], []
    for ring in design['rings']:
        indices, b = word(mag, ring)
        indices[ring] ^= (1-b)*HALF
        other = read(indices)
        alternatives.append([other, common] if b else [common, other])
        answers.append(b)
    pair = np.stack(alternatives)
    a = np.array(answers)
    if np.any((pair[:, 0] != pair[:, 1]) &
              (np.arange(T) < design['start'][..., None])[..., None]):
        raise ValueError('early dependence')
    axis = analyser(pair)
    measured = local(tape['rate'], faces)
    signed = (2*a-1)[:, None, None, None]*axis
    return dict(design=design, pair=pair, y=measured, bits=a, u=signed,
                x=spread.dot(signed, measured), mu=spread.dot(signed, common))


def collect():
    book = json.loads((HERE/'manifest.json').read_bytes())
    return {k: observe(k, row['receipts']) for k, row in book.items() if k.startswith('L2')}


def hands(key, row):
    """Account for every pre-contact turn on the two receiver hands."""
    info, tape, signs = round_trip.receive(key, row['receipts'])
    d = clock.design(info, (tape['lo']-tape['hi'])[:clock.STOP], signs[:clock.STOP])
    origins, ages = launch_radius.starts(info, T-1)
    d = d[d['write'] < T]
    if not np.array_equal(ages, d['age']):
        raise ValueError('unmatched hand intervals')
    result = []
    for h in HOMES:
        data = d[origins == h]
        last = sender_hand.last_read(key, row, info, tape, signs, h)
        if int(data['age'].sum())+last['covered'] != T:
            raise ValueError('uncovered interval')
        nominal = clock.score(data, LOW, RHO*LOW)
        early = nominal-clock.score(data, 0., 0.)
        to_end = early+(last['gain'] if last['end'] == T else 0.)
        # A long crossing on 6093 is sensitive in the fifth decimal.
        # Keep its comparison separate from the primary active window.
        if last['end'] > clock.STOP and not last['private']:
            last['plus'] = [round(p, 3) for p in last['plus']]
            last['gain'] = round(last['gain'], 3)
        result.append(dict(home=h, writes=data['write'].tolist(), receivers=data['receiver'].tolist(),
                           signs=data['plus'].astype(int).tolist(), last=last,
                           through44=to_end, gain=early+last['gain']))
    return result


def clocks():
    book = json.loads((HERE/'manifest.json').read_bytes())
    return {k: hands(k, r) for k, r in book.items() if k.startswith('L2')}


if __name__ == '__main__':
    result = clocks()
    (HERE/'centre_hands.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print([sum(v['gain'] for v in r) for r in result.values()])
