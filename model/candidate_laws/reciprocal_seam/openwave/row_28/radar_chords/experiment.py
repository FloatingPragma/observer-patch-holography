"""Blind, angle-free, static-vacuum radar test of the frozen OPH amplitude."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from mpmath import iv


iv.dps = 230
PIXEL = '1.6309682414'
MODELS = {'flat': 0, 'screen': 1, 'half_amplitude': '0.5', 'double_amplitude': 2}
RELEASE = '20261203-electric-seams-v1'
EVIDENCE = {'proper_clock', 'direct_optical_rays', 'repeated_sightlines', 'static_vacuum',
            'geodesic_centre', 'same_observer_domain', 'screen_scale'}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def interval(value):
    require(isinstance(value, list) and len(value) == 2 and
            all(isinstance(v, str) for v in value), 'Use two decimal strings per input interval')
    x = iv.mpf(value)
    require(x.a > -iv.inf and x.b < iv.inf, 'Nonfinite input interval')
    return x


def pack(x):
    return iv.nstr(x, 30)


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def positive(x, message):
    require(x.a > 0, message)
    return x


def intersection(x, y):
    lo, hi = max(x.a, y.a), min(x.b, y.b)
    if lo > hi:
        return None
    return iv.mpf([lo, hi])


def sinh(x):
    return (iv.exp(x) - iv.exp(-x)) / 2


def asinh_pos(x):
    return iv.ln(x + iv.sqrt(1 + x**2))


def sinhalf_sq(h, a, b, s):
    if h is None:
        return (s + a - b)*(s - a + b)/(4*a*b)
    return sinh(h*(s + a - b)/2)*sinh(h*(s - a + b)/2)/(sinh(h*a)*sinh(h*b))


def chord(h, a, b, q2):
    if h is None:
        return iv.sqrt((a - b)**2 + 4*q2*a*b)
    z = sinh(h*(a - b)/2)**2 + q2*sinh(h*a)*sinh(h*b)
    return 2*asinh_pos(iv.sqrt(z))/h


def shot(record, ids, scale, via):
    label = record['pulse_id']
    require(isinstance(label, str) and label and label not in ids, 'Missing or reused pulse identity')
    require(record['verified_station_order'] == via, f'Unexpected station order for {label}')
    ids.add(label)
    dwell = interval(record['central_count_dwell'])
    require(dwell.a >= 0, 'Negative or unbounded dwell correction')
    delta = interval(record['return_count']) - interval(record['launch_count']) - dwell
    return positive(delta*scale, f'Flight time unresolved for {label}')


def suffix(triangles, ids, scale, stations, a, b):
    require(set(triangles) == {'AB', 'BA'}, 'Both route orders are required')
    forward = shot(triangles['AB'], ids, scale, [stations['A'], stations['B']]) - a - b
    reverse = shot(triangles['BA'], ids, scale, [stations['B'], stations['A']]) - a - b
    common = intersection(forward, reverse)
    require(common is not None, 'Reversed triangle times disagree after corrections')
    return positive(common, 'Chord time unresolved')


def prepare(plan):
    require(plan['schema'] == 1 and isinstance(plan['observer'], str) and plan['observer'], 'Identify observer 0')
    require(plan['evidence_kind'] in ('native', 'synthetic'), 'Native and synthetic receipts must be distinguished')
    refs = plan['qualifications']
    require(set(refs) == EVIDENCE and all(isinstance(v, str) and v.strip() for v in refs.values()),
            'Record the independently audited qualification evidence')
    if plan['evidence_kind'] == 'native':
        identity = plan['run_manifest_sha256']
        require(plan['release'] == RELEASE and isinstance(identity, str) and len(identity) == 64 and
                all(ch in '0123456789abcdef' for ch in identity), 'Identify the electric release and exact run manifest')
        require('cell_area_in_planck_areas' in plan, 'Declare an independent interval for the calibrated screen scale')
    level = plan['level']
    require(type(level) is int and 0 <= level <= 202, 'Invalid design level')
    scale = positive(interval(plan['planck_times_per_clock_count']), 'Clock scale unresolved')
    radii = plan['round_trips']
    require(set(radii) == {'near', 'middle', 'far'}, 'Three independently ranged settings are required')
    stations = plan['stations']
    require(set(stations) == set(radii) and all(set(s) == {'A', 'B'} for s in stations.values()),
            'Name the two stations in each setting')
    names = [name for row in stations.values() for name in row.values()]
    require(all(isinstance(name, str) and name and name != plan['observer'] for name in names) and
            all(s['A'] != s['B'] for s in stations.values()), 'Station identities are invalid')
    ids = set()
    ranges = {}
    for tag, group in radii.items():
        require(set(group) == {'A', 'B'}, 'Record a radial return on each identified sightline')
        ranges[tag] = tuple(shot(group[direction], ids, scale, [stations[tag][direction]])/2
                            for direction in ('A', 'B'))
    for before, after in (('near', 'middle'), ('middle', 'far')):
        require(all(a.b < b.a for a, b in zip(ranges[before], ranges[after], strict=True)),
                'Independent radial ranges are not ordered on both sightlines')
    s0 = suffix(plan['near_triangles'], ids, scale, stations['near'], *ranges['near'])
    pixel = positive(interval(plan.get('cell_area_in_planck_areas', [PIXEL, PIXEL])), 'Screen scale unresolved')
    require(intersection(pixel, iv.mpf(PIXEL)) is not None, 'Screen scale excludes the registered nominal calibration')
    amplitude = 4*iv.pi/(20*4**level*pixel)   # (H t_P)^2, no curvature-detector input
    models = {}
    for name, factor in MODELS.items():
        h = iv.sqrt(amplitude*iv.mpf(factor)) if factor else None
        q2 = intersection(sinhalf_sq(h, *ranges['near'], s0), iv.mpf([0,1]))
        if q2 is None:
            models[name] = None
        else:
            models[name] = (h, q2, {tag: chord(h, *ranges[tag], q2) for tag in ('middle', 'far')})
    return models, scale, ids, ranges


def forecast(plan):
    models, _, _, _ = prepare(plan)
    return {'schema': 1, 'evidence_kind': plan['evidence_kind'], 'plan_sha256': digest(plan), 'level': plan['level'],
            'chord_planck_times_display_only': {name: ({tag: pack(x) for tag, x in result[2].items()}
                                                        if result is not None else None)
                                                 for name, result in models.items()}}


def score(plan, withheld, frozen_sha):
    require(digest(plan) == frozen_sha == withheld['plan_sha256'], 'Pre-registered plan digest differs')
    require(withheld['observer'] == plan['observer'], 'Different central observer in held records')
    require(set(withheld['triangles']) == {'middle', 'far'}, 'Both held ranges are required')
    models, scale, ids, ranges = prepare(plan)
    observed = {tag: suffix(legs, ids, scale, plan['stations'][tag], *ranges[tag])
                for tag, legs in withheld['triangles'].items()}
    retained = {}
    for name, model in models.items():
        retained[name] = False
        if model is None:
            continue
        h, q2, predictions = model
        for tag, prediction in predictions.items():
            if intersection(prediction, observed[tag]) is None:
                q2 = None
                break
            q2 = intersection(q2, sinhalf_sq(h, *ranges[tag], observed[tag]))
            if q2 is None:
                break
        retained[name] = q2 is not None
    if not retained['screen']:
        outcome = 'frozen_amplitude_excluded'
    elif sum(retained.values()) == 1:
        outcome = 'frozen_amplitude_distinguished_from_registered_controls'
    else:
        outcome = 'unresolved_between_registered_controls'
    return {'outcome': outcome, 'evidence_kind': plan['evidence_kind'], 'plan_sha256': frozen_sha, 'level': plan['level'],
            'native_premises_verified_by_this_script': False,
            'held_chord_planck_times_display_only': {tag: pack(x) for tag, x in observed.items()},
            'not_excluded_by_interval_comparisons': retained}


def read(path):
    return json.loads(Path(path).read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(required=True, dest='command')
    cmds.add_parser('forecast').add_argument('plan')
    reveal = cmds.add_parser('score')
    reveal.add_argument('plan')
    reveal.add_argument('withheld')
    reveal.add_argument('--frozen-sha256', required=True)
    args = parser.parse_args()
    try:
        plan = read(args.plan)
        if args.command == 'forecast':
            result = forecast(plan)
        else:
            result = score(plan, read(args.withheld), args.frozen_sha256)
    except (ValueError, TypeError, KeyError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
