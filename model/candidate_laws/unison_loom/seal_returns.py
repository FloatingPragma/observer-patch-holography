"""An out-and-back clock constraint using stationary terminal signs in the same sector."""
import json

import numpy as np

from . import flight, seal_rates, travel, travel_chart
from .travel import HERE, cf

ANGLE = np.pi/6


def trips(key, reverse=False):
    """Select by itinerary and analyser settings alone. A path ends at any ambiguous contact."""
    _, _, _, _, _, data = travel.prep(key)
    stop = json.loads((HERE/'manifest.json').read_bytes())[key]['writes']
    x, y = data['cross'].real, data['cross'].imag
    margin = abs(y)*np.cos(ANGLE)-abs(x)*np.sin(ANGLE)
    good = (data['age'] == 1) & (margin > .0001) & (data['origin'] != data['end'])
    index = {(int(data['write'][k]), int(data['origin'][k])):int(k) for k in np.flatnonzero(good)}
    if len(index) != good.sum():
        raise ValueError('ambiguous departure')
    found = []
    for path in flight.tracks(key, reverse):
        at = path['at']
        for pos in range(1, len(at)-1):
            a, b = at[pos-1:pos+1]
            t = path['start']+pos
            if a != at[pos+1] or a == b or (t, a) not in index or (t+1, b) not in index:
                continue
            ids = [index[t, a], index[t+1, b]]
            legs = data[ids]
            if legs['end'].tolist() != [b, a]:
                raise ValueError('solitary load and hand disagree')
            end = path['start']+len(at)-1
            found.append(dict(write=t, homes=[a,b,a], charge=int(path['kind']),
                              start=path['start'], last=end, seal=at[-1] if end == stop else None,
                              rows=ids, slopes=margin[ids].tolist(),
                              plus=legs['plus'].astype(int).tolist(),
                              chance=cf.plus(legs, ANGLE).tolist()))
    return sorted(found, key=lambda x:x['rows'])


def separation(key, pairs):
    """Minimum of the distances in the two published placements, one per pair."""
    d = travel.read(key)
    p = travel.locations(key)
    q = np.array(json.loads((HERE/'travel_chart.json').read_bytes())[key]['sites'], np.int64)
    travel.ev.certify(d, travel_chart.pairing(), p)
    travel_chart.certify(d, q)
    return [min(np.linalg.norm(x[i,:3]-x[j,:3])/travel.ev.UNIT for x in (p,q))
            for i,j,_ in pairs]


def gap(stationary, slope, distance, cells=262144):
    """Lower bound on the largest change of one conditional plus probability."""
    if slope <= 0 or slope > .5 or not 0 < distance < 1:
        raise ValueError('need positive sensitivity and a resolved separation')
    if np.any(stationary['tail']) or np.any(stationary['charge'] != -1):
        raise ValueError('need final vacancy resets')
    period = stationary['delivery']
    short = np.sqrt(1-(.998*distance)**2)
    radius = np.pi/cells
    omega = (2*np.arange(cells)+1)*radius
    p = cf.plus(stationary, ANGLE*period)
    bound = slope*np.maximum(ANGLE-short*omega, 0)
    for row, value in zip(stationary, p, strict=True):
        change = abs(cf.plus(row, row['delivery']*omega)-value)
        bound = np.maximum(bound, change)
    return float(bound.min()-.5*max(period)*radius-1.e-8)


def same_level():
    """Compare rest and travel at L2 with no inputs from L1 or from charged seals."""
    from . import route_clock

    seals = np.concatenate([seal_rates.record(k) for k in travel.KEYS])
    singles = seals[seals['charge'] == 0]
    # The likelihood numerator uses the declared angle, with no transfer of
    # a fitted clock rate. A second low-frequency band may remain.
    accepted = seal_rates.cover(singles, ANGLE, depth=13, alpha=np.exp(-4.3))
    rows, caps, masks = route_clock.group()
    moving = rows[masks['single']]
    if len(seals) != 1280 or len(moving) != 4390:
        raise ValueError('different terminal or active sample')
    scores = {}
    for rate in (.55, .63):
        scores[str(rate)] = {
            k:float(route_clock.advantage(moving, ANGLE, rate*caps[k][masks['single']]).sum())
            for k in ('fixed', 'retimed', 'shorter', 'endpoints')
        }
    # For each proposed rate use one of the two tests. Never multiply
    # a maximized fit into another prediction of the same outcomes.
    if max(b for _, b in accepted['delivery']) >= .55:
        raise ArithmeticError('the high-rate comparison no longer applies')
    return dict(terminal=len(singles), active=len(moving), delivery=accepted['delivery'],
                moving=scores, bound={k:min(4.3, v['retimed']) for k,v in scores.items()})


def run():
    scans = {key:trips(key) for key in travel.KEYS}
    key = 'L2-9093'
    rows = seal_rates.record(key)
    # Both bases at 22 and the odd basis at 23. Include the second return's seal too.
    seals = rows[[274,13,199,20]]
    if (seals['delivery'].tolist() != [22,22,23,24]
            or seals['home'].tolist() != [274,13,199,20]):
        raise ValueError('different terminal settings')
    keep = [r for r in scans[key] if r['seal'] is not None]
    if {r['seal'] for r in keep} != {20,274} or any(r['charge'] != -1 for r in keep):
        raise ValueError('unmatched vacancy returns')
    for r, d in zip(keep, separation(key, [r['homes'] for r in keep]), strict=True):
        r['distance'] = float(d)
        r['gap'] = gap(seals, min(r['slopes']), d)
    return dict(counts={k:len(v) for k,v in scans.items()},
                survivors={k:sum(r['seal'] is not None for r in v) for k,v in scans.items()},
                returns=keep, seal_plus=seals['plus'].astype(int).tolist())


if __name__ == '__main__':
    print(json.dumps(dict(returns=run(), clocks=same_level()), indent=2, allow_nan=False))
