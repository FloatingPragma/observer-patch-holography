"""Compare the hand turns between two fixed decoding times on the same history."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..clock_drift import instruments
from ..registration import period, prefix
from ..spectroscopy import carrier, drive
from . import experiment, results


def origins(info, data, triggered):
    """Trace each sign to its clock before the final appointment from the other ends."""
    mesh = reader.layout(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    code = words[mesh.pair[:, 1], :, mesh.slot[:, 1]].T
    last = np.zeros(mesh.n, int)
    owners = []
    for k, row in enumerate(code):
        origin = np.arange(mesh.n)
        active = (row//27 != row//3 % 3) & (abs(row//27-row//9 % 3) == 1)
        for edges in mesh.visits:
            x, y = mesh.pair[edges[active[edges]]].T
            origin[x], origin[y] = origin[y], origin[x]
        moved = np.zeros(mesh.n, bool)
        moved[mesh.pair[active].ravel()] = True
        age = k+1-last[origin]
        homes = np.flatnonzero(moved & (age <= carrier.WIDTH))
        sample = data[data['write'] == k+1]
        if (not np.array_equal(homes, sample['receiver'])
                or not np.array_equal(age[homes], sample['age'])):
            raise ValueError('inconsistent clock origins')
        owners.append(origin[homes])
        last[triggered[k]] = k+1
    return np.concatenate(owners)


def intervals(item, name, mode='known'):
    """Return one-based marks at the transmitter and at each band."""
    starts = np.array(item['labels'])
    stamps = dict(source=starts)
    for group, block in item['bands'].items():
        bounds = [row[mode][0][:2] for row in block[name]]
        if any(a != b or a is None for a, b in bounds):
            raise ValueError('ambiguous one percent prefix')
        stamps[group] = starts+np.array([a for a, b in bounds])
    return stamps


def panel(info, tape, h, settings, item, mode='known'):
    active = h != 0
    full = dict(whole=slice(0, len(h)))
    rows, _ = carrier.compile_rows(info, tape, active, settings, windows=full)
    data = rows['whole'][0]
    owner = origins(info, data, active)
    homes = {tag:rings[np.array(info['faces'])].all(axis=1)
             for tag, rings in prefix.groups(info, item['edge']).items()}
    homes['source'] = np.isin(np.arange(len(info['faces'])), item['homes'])
    if np.any(np.stack(list(homes.values())).sum(axis=0) > 1):
        raise ValueError('overlapping stations')
    contacts = period.apertures(info, item['edge'])
    out = {}
    for name in results.NAMES:
        sets = {}
        for tag, (a, b) in intervals(item, name, mode).items():
            pick = (homes[tag][owner] & (data['write']-data['age'] >= a)
                    & (data['write'] <= b))
            d = data[pick].copy()
            d['plus'] = h[d['write']-1, d['receiver']] > 0
            electric = period.readings(tape['lo'], tape['hi'], tape['close'],
                                       contacts[tag], int(a)-1, int(b)-1)
            sets[tag] = (d, electric)
        out[name] = sets
    return out


def pooled(cases):
    answer = {}
    for name in results.NAMES:
        readings = {k:{tag:e for tag, (_, e) in groups[name].items()}
                    for k, groups in cases.items()}
        hands = {}
        for tag in ('source', 'near', 'far'):
            pieces = [v[name][tag][0] for v in cases.values()]
            data = np.concatenate(pieces)
            angles = instruments.hand_set(data, True, carrier.WIDTH)
            hands[tag] = dict(counts=list(map(len, pieces)), angle=angles)
        ratio = period.compare(readings, 'far', 'near')
        near, far = (hands[tag]['angle'] for tag in ('near', 'far'))
        if near[0][0] > 0.:
            limits = [far[0][0]/near[-1][1], far[-1][1]/near[0][0]]
            ratio['hand'] = (ratio['label_ratio']*np.array(limits)).tolist()
        else:
            ratio['hand'] = None
        answer[name] = dict(hands=hands, ratio=ratio)
    return answer


def evaluate(archive, other, fresh, ldc):
    drive.verify(ldc)
    checked = json.loads((results.HERE/'timing.json').read_bytes())
    all_rows = {}
    output = {}
    for tag, records in [('archive', experiment.archive(archive, other)),
                         ('fresh', experiment.fresh(fresh, checked['manifests']))]:
        cases = {}
        for k, info, tape, h, *_ in records:
            if k not in checked[tag]['cases']:
                continue
            item = checked[tag]['cases'][k]
            packet = experiment.disclose(info, tape)
            if isinstance(packet, str):
                raise ValueError('no eligible pair')
            u, t, e = packet[2]
            if (item['labels'] != [t+1, u+1] or item['edge'] != e
                    or item['homes'] != reader.layout(info).pair[e].tolist()):
                raise ValueError('changed launch')
            cases[k] = panel(info, tape, h, carrier.transfers(ldc, info, tape), item)
        if list(cases) != list(checked[tag]['cases']):
            raise ValueError('different settlements')
        output[tag] = pooled(cases)
        all_rows.update(cases)
    return dict(**output, together=pooled(all_rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('archive', 'other', 'fresh', 'ldc'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    print(json.dumps(evaluate(args.archive, args.other, args.fresh, args.ldc),
                     allow_nan=False, separators=(',', ':')))
