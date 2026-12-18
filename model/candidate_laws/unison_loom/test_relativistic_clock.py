"""Independent checks on local clocks and interval counts, using the same deliveries."""
import json

import numpy as np
import pytest

from . import relativistic_clock as rc


def test_active_intervals_are_intersections_of_two_commitment_cones():
    info, tape, signs, receipts = rc.receive(rc.HERE/'records'/'L1-7092')
    parents, _, _ = rc.journal_range.active_chain(info, tape, signs,
                                                  receipts[0]['active_sha256'])
    dist = rc.distances(info['neighbors'])
    rows = rc.cf.observations('L1-7092', json.loads((rc.HERE/'manifest.json').read_text()))
    bad = rows[rows['age'] == rows['write']]
    with pytest.raises(ValueError):
        rc.counts(dist, bad)
    rows = rows[rows['age'] < rows['write']]
    for size, row in zip(rc.counts(dist, rows), rows, strict=True):
        u = row['origin']
        cones = [{u}]
        for _ in range(row['age']):
            cones.append(set(parents[list(cones[-1])].ravel()))
        assert size == sum(len(x & y) for x, y in zip(cones, reversed(cones)))
    altered = dict(info)
    raw = rc.sphere._codes(info).copy()
    raw[0, 0] ^= 1
    # A duplicated appointment no longer agrees with its other copy.
    import base64
    import zlib
    from hashlib import sha256
    altered['records'] = base64.b64encode(zlib.compress(raw.tobytes())).decode()
    altered['records_sha256'] = sha256(raw.tobytes()).hexdigest()
    with pytest.raises(ValueError, match='different contact'):
        rc.contacts(altered, tape)


def test_shell_boxes_enclose_direct_likelihood_including_wrapped_cells():
    key = 'L2-6093'
    book = json.loads((rc.HERE/'manifest.json').read_text())
    info, _, _, _ = rc.receive(rc.HERE/'records'/key)
    rows, hops, _, _, _ = rc.paired(info, rc.cf.observations(key, book))
    bound = rc.make_bound(rows, hops, 223)
    for u, v, s, t in [(0.,1.,0.,1.), (.99,1.,.997,1.), (.03,.06,.9,.99),
                       (.2,.2,.3,.3), (1.,1.,0.,0.), (.08,.09,.95,.96)]:
        high = bound(u,v,s,t)
        for alpha in np.linspace(u,v,4):
            for x in np.linspace(s,t,4):
                trial = 2*np.pi*alpha*rc.q(x, hops)
                assert rc.cf.score(rows, trial) <= high+1e-8
    example = rc.paired(info, rows)[-1]
    assert example['origin'] == 119
    for a,b,c in example['matches']:
        out, ret = rc.journal_range.ancestry(info['neighbors'], info['passes'], start=a)
        assert out[119] == b-a and ret[119] == c-a


def test_eight_receipts_and_controls():
    result = rc.run()
    saved = json.loads((rc.HERE/'relativistic_clock.json').read_text())
    assert result['individual'] == saved['individual']
    reports = result['individual'].values()
    assert sum(x['later'] for x in reports) == 175920
    assert not any(x['mismatches'] for x in reports)
    assert all(x['nonclosing'] and x['rejects'] for x in reports)
    for key in ('all', 'shorter'):
        for label in ['echo', 'stay']:
            x = result[key][label]
            assert x['n'] == saved[key][label]['n']
            for field in ('x_min', 'lower_at_13', 'half_gain_lower'):
                assert x[field] == pytest.approx(saved[key][label][field], abs=1e-6)
        for dim in ('3','4'):
            gain = result[key]['count'][dim]['gain_lower']
            assert gain == pytest.approx(saved[key]['count'][dim]['gain_lower'], abs=1e-6)
    assert result['all']['echo']['lower_at_13'] > .5 > result['shorter']['echo']['lower_at_13']
    assert result['all']['stay']['lower_at_13'] == 0
