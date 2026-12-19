"""Reconstruct separate decision intervals from the saved Spindle reports.

Stig Norland's comparison of readers and sensitivity to omitting one history.
"""
import json
from pathlib import Path
from statistics import geometric_mean


def intervals(row, reader):
    """Count local reports between marks. A joint word cannot supply a missing mark."""
    start, end, _ = row['launch']
    spans = []
    for band in ('near', 'far'):
        first, second, _ = row['decisions'][band][reader]
        if first is None or second is None:
            return None
        a, b = start + first[0], end + second[0]
        if not (start < end and start < a < b and end < b):
            raise ValueError('invalid decision order')
        spans.append(b - a)
    return tuple(spans)


def compare(decisions, measurements):
    """Cross-check the calibrated intervals and compare both readers on the same launches."""
    if decisions.keys() != measurements.keys() or len(decisions) < 2:
        raise ValueError('need matching histories for the omission test')
    ratios, changes, reversals, missing = {}, [], {}, []
    for name, row in decisions.items():
        calibrated = intervals(row, 'calibrated')
        start, end, _ = row['launch']
        labels = measurements[name]
        if (end - start != labels['source']['labels'] or
                calibrated != (labels['near']['labels'], labels['far']['labels'])):
            raise ValueError(f'{name} decision marks disagree with the electric meter intervals')
        near, far = calibrated
        ratios[name] = far / near
        changes.append(far - near)
        direction = intervals(row, 'direction')
        if direction is None:
            missing.append(name)
        else:
            dn, df = direction
            if (far - near) * (df - dn) < 0:
                reversals[name] = [far - near, df - dn]

    omitted = {key: geometric_mean(v for k, v in ratios.items() if k != key) for key in ratios}
    return dict(shorter=sum(d < 0 for d in changes), equal=changes.count(0),
                longer=sum(d > 0 for d in changes), far_over_near=geometric_mean(ratios.values()),
                without=omitted, opposite_signs=reversals, incomplete_direction=missing)


def report():
    here = Path(__file__).parent
    decisions = json.loads((here/'prefix.json').read_bytes())
    measurements = json.loads((here/'period.json').read_bytes())
    repeat = json.loads((here/'repeat.json').read_bytes())
    result = {arm: compare(decisions[arm]['cases'], measurements[arm]['cases'])
              for arm in ('spindle', 'javascript')}
    result['repeat'] = compare(repeat['decisions'], repeat['cases'])
    return result


if __name__ == '__main__':
    print(json.dumps(report(), allow_nan=False, indent=2))
