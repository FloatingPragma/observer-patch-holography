"""Independent synthetic geometry, not Reciprocal Seam measurements."""

from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest

from mpmath import mp

if __package__:
    from . import experiment as e
else:
    import experiment as e


def packet(level=13, factor=1, counts='horizon', error='1e-14'):
    # Independent optical distances from the Lorentz hyperboloid inner product.
    # The decoder uses the subtracted hyperbolic half-angle formula instead.
    with mp.workdps(345):
        h0 = mp.sqrt(mp.pi/(5*4**level*mp.mpf('1.6309682414')))
        h = h0 * mp.sqrt(factor)
        d = 1/(2*h0) if counts == 'horizon' else mp.mpf(counts)
        radius = {'near': (d, d), 'middle': (2*d, mp.mpf('2.02')*d), 'far': (3*d, mp.mpf('3.03')*d)}
        direction_dot = mp.mpf('0.1')
        err = mp.mpf(error)
        plan = {'schema': 1, 'evidence_kind': 'synthetic', 'level': level, 'observer': 'control-centre',
                'qualifications': {x: 'synthetic only' for x in e.EVIDENCE},
                'planck_times_per_clock_count': ['1','1'], 'stations': {}, 'round_trips': {}}
        withheld = {'observer': plan['observer'], 'triangles': {}}

        def timestamp(v):
            return [mp.nstr(v-err, 240), mp.nstr(v+err, 240)]

        def receipt(tag, suffix, leg, station_order):
            # Nonzero and different turnaround and different local origins are deliberately applied.
            wait = mp.mpf('0.004') if suffix.endswith('AB') else mp.mpf('0.007')
            start = mp.mpf(100+len(tag)+len(suffix))
            return {'pulse_id': f'{tag}-{suffix}', 'verified_station_order': station_order,
                    'central_count_dwell': [mp.nstr(wait, 10)]*2,
                    'launch_count': timestamp(start), 'return_count': timestamp(start+leg+wait)}

        for tag, (a, b) in radius.items():
            i, j = f'{tag}-beacon-A', f'{tag}-beacon-B'
            plan['stations'][tag] = {'A': i, 'B': j}
            plan['round_trips'][tag] = {'A': receipt(tag, 'radial-A', 2*a, [i]),
                                        'B': receipt(tag, 'radial-B', 2*b, [j])}
            if h:
                inner_product = mp.cosh(h*a)*mp.cosh(h*b)-direction_dot*mp.sinh(h*a)*mp.sinh(h*b)
                s = mp.acosh(inner_product)/h
            else:
                s = mp.sqrt(a*a+b*b-2*a*b*direction_dot)
            triangles = {'AB': receipt(tag, 'triangle-AB', a+b+s, [i,j]),
                         'BA': receipt(tag, 'triangle-BA', a+b+s, [j,i])}
            if tag == 'near':
                plan['near_triangles'] = triangles
            else:
                withheld['triangles'][tag] = triangles
        withheld['plan_sha256'] = e.digest(plan)
        return plan, withheld


class TestControls(unittest.TestCase):
    def setUp(self):
        self.addCleanup(setattr, e.iv, "dps", e.iv.dps)
        e.iv.dps = 230

    def verify(self, plan, held):
        return e.score(plan, held, e.digest(plan))

    def test_positive(self):
        p, h = packet()
        f = e.forecast(p)
        self.assertEqual(f['plan_sha256'], h['plan_sha256'])
        r = self.verify(p,h)
        self.assertEqual(r['outcome'], 'frozen_amplitude_distinguished_from_registered_controls')
        self.assertFalse(r['native_premises_verified_by_this_script'])
        self.assertEqual(r['evidence_kind'], 'synthetic')

    def test_flat_and_wrong_positive_amplitude(self):
        for factor, tag in [(0, 'flat'), (2, 'double_amplitude')]:
            p, h = packet(factor=factor)
            r = self.verify(p,h)
            self.assertEqual(r['outcome'], 'frozen_amplitude_excluded')
            self.assertTrue(r['not_excluded_by_interval_comparisons'][tag])

    def test_tiny_signal_and_resolution_floor(self):
        p, h = packet(level=202, counts='7904', error='1e-140')
        self.assertEqual(self.verify(p,h)['outcome'], 'frozen_amplitude_distinguished_from_registered_controls')
        p, h = packet(level=202, counts='7904', error='1e-100')
        self.assertEqual(self.verify(p,h)['outcome'], 'unresolved_between_registered_controls')

    def test_blinding_identity_and_path_controls(self):
        p, h = packet()
        with self.assertRaisesRegex(ValueError, 'digest'):
            e.score(p, h, '0'*64)
        wrong = deepcopy(h)
        a = wrong['triangles']['far']['AB']
        a['verified_station_order'].reverse()
        with self.assertRaisesRegex(ValueError, 'station order'):
            self.verify(p,wrong)
        with self.assertRaisesRegex(ValueError, 'different central observer|Different central observer'):
            self.verify(p,dict(h, observer='someone else'))
        wrong = deepcopy(h)
        a = wrong['triangles']['far']['AB']
        a['central_count_dwell'] = ['1','1']
        with self.assertRaisesRegex(ValueError, 'Reversed triangle times disagree'):
            self.verify(p,wrong)
        p['evidence_kind'] = 'native'
        p['run_manifest_sha256'] = 'placeholder'
        p['release'] = e.RELEASE
        with self.assertRaisesRegex(ValueError, 'exact run manifest'):
            e.forecast(p)


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--write-demo':
        folder = Path(sys.argv[2])
        folder.mkdir(parents=True, exist_ok=True)
        plan, withheld = packet()
        for name, data in [('synthetic-plan.json', plan), ('synthetic-held.json', withheld)]:
            (folder/name).write_text(json.dumps(data, indent=2, sort_keys=True)+'\n')
        print(e.digest(plan))
    else:
        unittest.main()
